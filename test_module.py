#!/usr/bin/env python

""" Module of bits to define prior,lnlike,and lnprob for MCMC/Multinest """
from __future__ import print_function
import time
import math
import numpy as np
import scipy as sp
import gc
from forward_model.build import ciamod
import TPmod
import os
import sys
import pickle
from forward_model.build import forwardmodel
import cloud_dic_new
from builtins import str
from builtins import range
from scipy import interpolate
from scipy.interpolate import interp1d
from scipy.interpolate import InterpolatedUnivariateSpline
import interp_tools
from astropy.convolution import convolve, convolve_fft
from astropy.convolution import Gaussian1DKernel
from specops import prism_non_uniform
from specops import conv_uniform_R
from specops import conv_uniform_FWHM
from specops import conv_non_uniform_R
from collections import namedtuple
import utils
import settings
import gas_nonuniform
import Priors
from rotBroadInt import rot_int_cmj as rotBroad
from specops import proc_spec


__author__ = "Fei Wang"
__copyright__ = "Copyright 2024 - Fei Wang"
__credits__ = ["Fei Wang", "Ben Burningham"]
__license__ = "GPL"
__version__ = "0.2"  
__maintainer__ = ""
__email__ = ""
__status__ = "Development"


def lnprob(theta,re_params):

    """
    Compute the log-posterior probability ln P(theta | data).

    This function evaluates the log-prior and log-likelihood for a given
    parameter vector and returns their sum. If the parameters violate the
    prior bounds or lead to non-finite values, the posterior is set to -inf.

    Parameters
    ----------
    theta : array_like
        Model parameter vector at which to evaluate the posterior.
        Typically a 1D array of length N_params.

    re_params : object or dict
        retrieval parameters dictionary  passed to the Priors and likelihood
        functions.

    Returns
    -------
    lnprb : float
        Log-posterior probability (log-prior + log-likelihood). Returns -np.inf
        if the parameters are rejected by the priors or if NaNs occur.
    """

    args_instance=settings.runargs
    Priors_instance =Priors.Priors(theta,re_params,args_instance)
    # now check against the priors, if not beyond them, run the likelihood
    lp = Priors_instance.priors
    if not np.isfinite(lp):
        return -np.inf
    # run the likelihood
    lnlike_value = lnlike(theta,re_params)

    lnprb = lp+lnlike_value
    if np.isnan(lnprb):
        lnprb = -np.inf
    return lnprb
                                          

def lnlike(theta,re_params):

    """
    Compute the log-likelihood  for a given parameter vector.

    This function generates a model spectrum for the current parameter set,
    processes it into the observed space, and evaluates a Gaussian log-likelihood
    against the observed spectrum. It supports both uniform and non-uniform
    spectral resolution, optional tolerance parameters, and additional
    smoothing priors in MultiNest mode for temperature–pressure profiles.

    Parameters
    ----------
    theta : array_like
        Model parameter vector (1D array) containing all free parameters in the
        order defined by `re_params`.

    re_params : object
        Retrieval parameter container. Must contain:
        - dictionary : parameter definitions and metadata
        - samplemode : sampler type (e.g. "mcmc,multinest")
        ...

    Returns
    -------
    lnlike : float
        Log-likelihood value. Returns -np.inf if NaNs are encountered.
    """

    all_params,all_params_values =utils.get_all_parametres(re_params.dictionary) 
    #make instrument instance as input parameter
    #arg_instance, save R-file into arg_instance
    params_master = namedtuple('params',all_params)
    params_instance = params_master(*theta)
    args_instance=settings.runargs

    # configuration arguments
    press=args_instance.press
    obspec=args_instance.obspec
    proftype=args_instance.proftype
    do_fudge=args_instance.do_fudge
    do_shift=args_instance.do_shift
    do_scales=args_instance.do_scales
    do_conv=args_instance.do_conv

    if re_params.samplemode.lower() in ('multinest', 'nautilus') and proftype == 4:
        # The cube transform handles independent priors; the temperature
        # constraint couples the gradients and must reject in the likelihood.
        intemp = np.array([getattr(params_instance, key)
                           for key in re_params.dictionary['pt']['params']])
        if not Priors.pt4_profile_is_valid(
                params_instance.Tbottom, args_instance.coarsePress, press, intemp):
            return -np.inf

    if (re_params.samplemode.lower() in ('multinest', 'nautilus') and proftype == 7
            and not re_params.dictionary['pt'].get('inversion', False)):
        # Non-inversion: the cube transform orders T1 < T2 < T3 < Tconnect,
        # but the spline between nodes can still turn over. Require T(P) to
        # increase with P, as in the MCMC non-inversion prior.
        intemp = np.array([getattr(params_instance, key)
                           for key in re_params.dictionary['pt']['params']])
        T = TPmod.set_prof(proftype, args_instance.coarsePress, press, intemp)
        if np.any(np.diff(T) < 0.0):
            return -np.inf

    # ---- Generate the forward model spectrum ----
    # for MCMC runs we don't want diagnostics
    gnostics = 0
    trimspec, photspec,tauspec,cfunc = modelspec(theta,re_params,args_instance,gnostics)

    lnLik = 0.0

    # Process the model spectrum into observed space (scaling, shifting, etc.)
    wave,outspec=proc_spec(inputspec=trimspec, theta=params_instance, re_params=re_params, args_instance=args_instance, do_scales=do_scales, do_shift=do_shift,do_conv=do_conv)

    # ---- Case 1: Uniform spectral resolution (FWHM) ----
    if args_instance.fwhm is not None:
        if (do_fudge == 1):
            s=obspec[2,:]**2 + 10.**params_instance.tolerance_parameter_1
        else:
            s= obspec[2,:]**2

        lnLik=-0.5*np.sum((((obspec[1,:] - outspec)**2) / s) + np.log(2.*np.pi*s))

    # ---- Case 2: Non-uniform spectral resolution (user-supplied R file) ----
    else:
        #Non-uniform R, the user provides the R file with flags for the number and location of the tolerance and scale parameters
        #the columns of the R file as follows: R, wl, tol_flag,scale_flag
        log_f_param = args_instance.logf_flag
        scales_param = args_instance.scales
        region_flags = np.unique(np.vstack((log_f_param, scales_param)).T, axis=0)#get unique values as a 2 column array [logf,scales]
        
        #for i,j in region_flags:
        for logf_flag_val, scale_flag_val in region_flags: #loop thru them, so we get each flags
            or_indices = np.where( (log_f_param == logf_flag_val) & (scales_param == scale_flag_val) ) #getting wl regions where both conditions are met

            if (do_fudge == 1) and (logf_flag_val > 0):
                tol_param_name=f'tolerance_parameter_{int(logf_flag_val)}'
                tol_param_index=params_instance._fields.index(tol_param_name)
                s_i = obspec[2, or_indices]**2 + 10.**params_instance[tol_param_index]
            else:
                s_i = obspec[2, or_indices]**2

            lnLik_i = -0.5 * np.sum(((obspec[1, or_indices] - outspec[or_indices])**2) / s_i + np.log(2.*np.pi*s_i))
            lnLik += lnLik_i
       
    if np.isnan(lnLik):
        lnLik = -np.inf


    # ---- Additional smoothing / prior terms for nested-sampling temperature profiles ----
    # (MultiNest and nautilus share the unit-cube prior, so these terms go here)
    samplemode=re_params.samplemode.lower()
    if samplemode in ("multinest", "nautilus"):
        if proftype==1 or proftype==77:
            intemp_keys = list(re_params.dictionary['pt']['params'].keys())
            intemp = np.array([getattr(params_instance, key) for key in intemp_keys])
            T=intemp[1:]

            if proftype==77:
                T = np.empty([press.size])
                T[:] = -100.
                delta= np.exp(params_instance.lndelta)
                alpha=params_instance.alpha
                P1 = ((1/delta)**(1/alpha))
                # put prior on P1 to put it shallower than 100 bar   
                if  (1 < alpha  < 2. and P1 < 100. and P1 > press[0]
                    and params_instance.T1 > 0.0 and params_instance.T2 > 0.0 and params_instance.T3 > 0.0 and params_instance.Tint >0.0):
                    T = TPmod.set_prof(proftype,args_instance.coarsePress,press,intemp) # allow inversion 

            # bits for smoothing in prior
            gam = params_instance.gamma

            if (gam>0 and  (min(T) > 1.0) and (max(T) < 6000.)):
                diff=np.roll(T,-1)-2.*T+np.roll(T,1)
                pp=len(T)
                logbeta = -5.0
                beta=10.**logbeta
                alpha=1.0
                x=gam
                invgamma=((beta**alpha)/math.gamma(alpha)) * (x**(-alpha-1)) * np.exp(-beta/x)
                prprob = (-0.5/gam)*np.sum(diff[1:-1]**2) - 0.5*pp*np.log(gam) + np.log(invgamma)

                lnLik+=prprob
        
    return lnLik


def modelspec(theta,re_params,args_instance,gnostics):

    """
    Generate a forward model spectrum and associated diagnostic products.

    This function builds the atmospheric state (T-P profile, gas abundances,
    cloud properties, gravity and radius scaling), calls the radiative transfer
    forward model, and returns the trimmed spectrum together with cloud and
    gas photospheric pressures and contribution functions.

    It supports both chemical-equilibrium and fixed-VMR chemistry, multiple
    temperature-pressure profile types, patchy cloud coverage, and optional
    diagnostic outputs.

    Parameters
    ----------
    theta : array_like
        Model parameter vector (1D array) containing all free parameters.

    re_params : object
        Retrieval parameter container. Must include:
        - dictionary : parameter definitions
        - samplemode : "mcmc" or "multinest"

    args_instance : object
        Runtime configuration containing observational data, grids, cloud maps,
        chemistry flags, and forward-model configuration.

    gnostics : int
        Diagnostic flag:
        - 0 : no contribution functions / photospheres computed (fast, default for MCMC)
        - 1 : compute cloud photosphere, gas photosphere, and contribution functions

    Returns
    -------
    trimspec : ndarray, shape (2, nwave)
        Trimmed model spectrum [wavelength, flux], reversed into ascending order.

    cloud_phot_press : ndarray, shape (npatches, nwave)
        Pressure at which cloud optical depth reaches unity (cloud photosphere).

    other_phot_press : ndarray, shape (npatches, nwave)
        Pressure at which non-cloud optical depth reaches unity (gas photosphere).

    cfunc : ndarray, shape (npatches, nwave, nlayers)
        Contribution function as a function of patch, wavelength, and pressure layer.
        none when gnostics == 0 (not computed).
    """

    all_params,all_params_values =utils.get_all_parametres(re_params.dictionary) 
    params_master = namedtuple('params',all_params)
    params_instance = params_master(*theta)


    # Unpack all necessary parameters into local variables
    press=args_instance.press
    obspec=args_instance.obspec
    proftype=args_instance.proftype
    do_fudge=args_instance.do_fudge
    #gpoints=args_instance.gpoints
    #weights=rgs_instance.weights
 
        
    nlayers = press.size
    # ---- Chemistry: free chemistry 
    if args_instance.chemeq == 0:
        gas_keys = re_params.dictionary['gas'].keys()
        gas_keys=list(gas_keys)
        invmr=np.array([getattr(params_instance, key) for key in gas_keys])

   # ---- Chemistry: chemical equilibrium
    else:
        mh  = params_instance.mh
        co =  params_instance.co

        mfit = interp1d(args_instance.metscale,args_instance.gases_myP,axis=0)
        gases_myM = mfit(mh)
        cfit = interp1d(args_instance.coscale,gases_myM,axis=0)
        invmr = cfit(co)

    # ---- Radius, gravity, and distance scaling ----
    if re_params.samplemode in ('multinest', 'nautilus'):
        M= params_instance.M
        R= params_instance.R* 69911e3
        GM = (6.67E-11 * M*1.898e27)
        logg = np.log10(100.* GM / R**2.)
        D = (args_instance.dist + (np.random.randn()*args_instance.dist_err)) * 3.086e16
        # D = dist * 3.086e16
        R2D2 = R**2. / D**2.

    if re_params.samplemode=='mcmc':
        R2D2= params_instance.r2d2
        logg=params_instance.logg

    # ---- Patchy cloud coverage ----   
    npatches = args_instance.cloudmap.shape[0]
    if (npatches > 1):
        prat =  params_instance.fcld
        pcover = np.array([prat,(1.-prat)])

    else:
        pcover = 1.0
        
   
   # ---- Unpack cloud parameters ----
    cloudparams=cloud_dic_new.cloud_unpack(re_params,params_instance)
    ndim = len(theta)


    # ---- Unpack temperature–pressure profile parameters----
    intemp_keys = list(re_params.dictionary['pt']['params'].keys())
    intemp = np.array([getattr(params_instance, key) for key in intemp_keys])

    if (proftype == 1):
        gam = params_instance.gamma
        intemp=intemp[1:]

    elif (proftype == 77):
        gam = params_instance.gamma
        intemp=intemp[1:]
    elif (proftype == 2 or proftype ==3 or proftype ==7 or proftype == 4):
        intemp=intemp
    elif (proftype == 9):
        intemp = args_instance.prof

    else:
        raise ValueError("not valid profile type %s" %proftype)

     # Generate temperature profile
    temp = TPmod.set_prof(proftype,args_instance.coarsePress,press,intemp)

    # ---- Gas abundance profiles ----
    ngas = len(args_instance.gaslist)
    # log10 fractions of e-, H, H- and (from the current tables) H2 and He:
    # see utils.BFF_SPECIES
    nbff = 3
    if args_instance.chemeq == 0 and args_instance.do_bff == 1:
        nbff = np.shape(args_instance.bff_raw)[-1]
    elif args_instance.chemeq == 1:
        # leading columns of gases_myP before the gases: 5 (e-, H, H-, H2,
        # He), or 3 (e-, H, H-) in runargs pickled before that change
        nbff = invmr.shape[2] - ngas
    bff = np.zeros([nbff,nlayers],dtype="float64")
    # check if its a fixed VMR or a profile from chem equilibrium
    # VMR is log10(VMR) !!!
    if args_instance.chemeq == 1:
        # Chemical equilibrium: profile already defined on T–P grid
        ng = invmr.shape[2]
        ngas = ng - nbff
        # cubic spline in T for every layer and gas at once, evaluated at each
        # layer's temperature (was one InterpolatedUnivariateSpline per pair)
        nT = args_instance.ceTgrid.size
        at_T = interp_tools.cubic_columns(
            args_instance.ceTgrid, invmr.reshape(nT, nlayers * ng),
            np.repeat(np.asarray(temp, dtype=float), ng)).reshape(nlayers, ng)
        bff[:, :] = at_T[:, :nbff].T
        logVMR = np.ascontiguousarray(at_T[:, nbff:].T, dtype='d')
        

    else:
        # Fixed VMR case
        # chemeq = 0
        logVMR = np.empty((ngas,nlayers),dtype='d')
        alkratio = 16.2 #  from Asplund et al (2009)

        tmpvmr = np.empty(ngas,dtype='d')
        # Alkali splitting (Na / K / Cs special cases)
        if (args_instance.gaslist[len(args_instance.gaslist)-1] == 'na' and args_instance.gaslist[len(args_instance.gaslist)-2] == 'k'):
            tmpvmr[0:(ngas-2)] = invmr[0:-1]
            tmpvmr[ngas-2] = np.log10(10.**invmr[-1] / (alkratio+1.)) # K
            tmpvmr[ngas-1] = np.log10(10.**invmr[-1] * (alkratio / (alkratio+1.))) # Na
        elif (args_instance.gaslist[len(args_instance.gaslist)-1] == 'cs'):
            #f values are ratios between Na and (K+Cs) and K and Cs respectively
            f1 = 1.348
            f2 = 8912.5
            tmpvmr[0:(ngas-3)] = invmr[0:-1]
            tmpvmr[ngas-1] = np.log10(10.**invmr[-1] / ((f1+1)*(f2+1))) # Cs
            tmpvmr[ngas-2] = np.log10(10.**invmr[-1] * (f1 /(f1+1)) ) # Na
            tmpvmr[ngas-3] = np.log10(10.**invmr[-1] - 10.**tmpvmr[ngas-2] - 10.**tmpvmr[ngas-1]) #K
        else:
            tmpvmr[0:ngas] = invmr[0:ngas]
        
        # Broadcast vertically
        for i in range(0,ngas):
            logVMR[i,:] = tmpvmr[i]

       # ---- Non-uniform vertical gas profiles ----
        gastype_values = [info['gastype'] for key, info in re_params.dictionary['gas'].items() if 'gastype' in info]
            
        for i in range(len(gastype_values)):
            if gastype_values[i] in ("N", "I"):
                P_gas= getattr(params_instance, utils.gas_parameter_name(re_params.dictionary, gas_keys[i], "p_ref"))
                gas_alpha= getattr(params_instance, utils.gas_parameter_name(re_params.dictionary, gas_keys[i], "alpha"))
                t_gas= getattr(params_instance, gas_keys[i])
                if gastype_values[i] == "N":
                    profile_function = gas_nonuniform.non_uniform_gas
                    #profile_function = gas_nonuniform.non_uniform_gas_inverted
                else:
                    profile_function = gas_nonuniform.non_uniform_gas_inverted
                gas_profile = profile_function(press, P_gas, t_gas, gas_alpha)
                logVMR[i]=gas_profile

    # ---- Cloud profiles ----
    # now need to translate cloudparams in to cloud profile even
    # if do_clouds is zero..
    cloudprof,cloudrad,cloudsig = cloud_dic_new.atlas(re_params,cloudparams,press)
    cloudprof = np.asfortranarray(cloudprof,dtype = 'float64')
    cloudrad = np.asfortranarray(cloudrad,dtype = 'float64')
    cloudsig = np.asfortranarray(cloudsig,dtype = 'float64')
    pcover = np.asfortranarray(pcover,dtype = 'float32')
    cloudsize = np.asfortranarray(args_instance.cloudsize,dtype = 'i')
    cloudmap = np.asfortranarray(args_instance.cloudmap,dtype = 'i')

    # ----  Now get the BFF stuff sorted ----
    if (args_instance.chemeq == 0 and args_instance.do_bff == 1):
        bff_grid = args_instance.bff_raw
        hminus_config = re_params.dictionary.get('hminus', {})
        perturb_hminus = hminus_config.get('enabled', False)
        if perturb_hminus:
            if bff_grid.ndim != 5:
                raise ValueError(
                    "H- perturbation requires sort_bff_and_CE_met output")
            metallicity = hminus_config.get("fixed_met")
            if metallicity is None:
                metallicity = params_instance.met
            mfit = interp1d(args_instance.metscale, bff_grid, axis=0)
            bff_at_met = mfit(metallicity)
            cfit = interp1d(args_instance.coscale, bff_at_met, axis=0)
            ions_at_met_co = cfit(hminus_config.get('fixed_co', 1.0))

            # Interpolate log10 ion abundances from the CE pressure grid onto
            # the model pressure grid only after selecting met and fixed C/O.
            # linear in Pgrid (as the k=1 splines were), all T and ions at once
            log_ions = np.log10(ions_at_met_co)              # (nT, nP, 3)
            bff_grid = interp_tools.linear_columns(
                args_instance.Pgrid, np.moveaxis(log_ions, 1, 0)[:, :, None, :],
                np.log10(press)[None, :, None])               # (nT, nlayers, 3)

        # linear in T (as the k=1 splines were), every layer and ion at once
        bff[:, :] = interp_tools.linear_columns(
            args_instance.ceTgrid, bff_grid[:, :nlayers, :],
            np.asarray(temp, dtype=float)[:, None]).T

        if perturb_hminus:
            if hminus_config.get('zero_perturbation', False):
                # At zero amplitude, centre and width have no effect; retain smoothing.
                bff[2, :] = gas_nonuniform.gas_PT_perturbation(
                    press, bff[2, :], 0.0, 0.0, 0.0)
            else:
                bff[2, :] = gas_nonuniform.gas_PT_perturbation(
                    press, bff[2, :], params_instance.logP_ref_hmins,
                    params_instance.dp_hmins, params_instance.abun_var_hmins)

    bff = np.asfortranarray(bff, dtype='float64')
    press = np.asfortranarray(press,dtype='float32')
    temp = np.asfortranarray(temp,dtype='float64')
    logVMR = np.asfortranarray(logVMR,dtype='float64')
    
    # Diagnostics below.
    # make_cf = get a contribution function
    # clphot = get pressure for cloud_tau = 1.0 as function of wavelength
    # ^^ i.e the cloud photosphere
    # ophot = get pressures for tau(not cloud) = 1.0 as function of wavelength]
    # ^^ i.e. the photosphere due to other (gas phase) opacities)

    # Set clphot,ophot and cfunc as we don't need these in the emcee run

    # Array for the contribution function, filled in place by marv.
    # A dummy 1x1x1 array unless the contribution function is wanted.
    if gnostics:
        cfunc = np.zeros((npatches, args_instance.inwavenum.size, nlayers), dtype='float64', order='F')
        cloud_phot_press = np.zeros((npatches, args_instance.inwavenum.size), dtype='float64', order='F')
        other_phot_press =  np.zeros((npatches, args_instance.inwavenum.size), dtype='float64', order='F')
    else:
        cfunc = np.zeros((1, 1, 1), dtype='float64', order='F')
        cloud_phot_press = np.zeros((1, 1), dtype='float64', order='F')
        other_phot_press = np.zeros((1, 1), dtype='float64', order='F')

    nwave = args_instance.inwavenum.size
    out_spec = np.asfortranarray(np.zeros([2,nwave],dtype='d'))

    # Sum of number fractions in each layer, as main_mod.f90 forms it:
    # - do_bff = 1, 5-row bff: the table's e-, H, H-, H2 and He are rescaled
    #   to fill what the retrieved gases leave, so only those gases count.
    # - do_bff = 1, 3-row bff: retrieved gases + e- + H + H-; H2/He split
    #   the rest.
    # - do_bff = 0: retrieved gases only (e-, H, H- are zero).
    # If this reaches 1 in any layer there is no room for H2/He: not a valid
    # atmosphere. The Fortran stops the whole run (error stop) in the last
    # two cases, so reject the model here, before calling marv.
    layer_sum = np.sum(np.power(10.0, logVMR), axis=0)
    if args_instance.do_bff == 1 and bff.shape[0] < 5:
        layer_sum = layer_sum + np.sum(np.power(10.0, bff[0:3, :]), axis=0)
    if np.any(layer_sum >= 1.0):
        # no spectrum: wavelength row as marv would fill it, NaN flux,
        # so lnlike returns -inf
        out_spec[0, :] = 1e4 / args_instance.inwavenum
        out_spec[1, :] = np.nan
    else:
        #now we can call the forward model
        forwardmodel.marv(temp,logg,R2D2,args_instance.gasnames,args_instance.gasmass,logVMR,pcover,cloudmap,args_instance.cloud_opaname,cloudsize,settings.cloudata,args_instance.miewave,args_instance.mierad,cloudrad,cloudsig,cloudprof,args_instance.inlinetemps,press,args_instance.inwavenum,settings.linelist,settings.cia,args_instance.ciatemps,args_instance.use_disort,gnostics,args_instance.do_bff,bff,out_spec,cloud_phot_press,other_phot_press,cfunc)

    if (gnostics == 0):
        cfunc = None   # not computed when gnostics == 0    

    out_spec[0,:] =  out_spec[0,::-1]
    out_spec[1,:] =  out_spec[1,::-1]
    


    return out_spec, cloud_phot_press,other_phot_press,cfunc


