#!/usr/bin/env python

""" Module of bits for setting up T-P profile for Brewster"""
import math
import gc
import numpy as np
import scipy as sp
from scipy import interpolate
from astropy.convolution import convolve, Box1DKernel,Gaussian1DKernel


__author__ = "Ben Burningham"
__copyright__ = "Copyright 2016 - Ben Burningham"
__credits__ = ["Ben Burningham"]
__license__ = "GPL"
__version__ = "0.1"
__maintainer__ = "Ben Burningham"
__email__ = "burninghamster@gmail.com"
__status__ = "Development"



# This code takes in parameters for T-P profile and spit out the profile
# Type 1 is the knots for a spline
# Type 2 is a Madhusudhan & Seager 2009 parameterised profile, no inversion
# i.e. T1,P1 == T2,P2
# Type 3 is Madhusudhan & Seager 2009 with an inversion
# Type 7 is Molliere+2020,2021 w/o inversion, and dry adiabat (instead of moist)


def set_prof(proftype, coarsePress,press,intemp):
    """
    Construct a temperature-pressure (T-P) profile on a fine pressure grid.

    This routine supports multiple analytic / spline-based profile parameterizations
    commonly used in exoplanet / brown dwarf atmospheric retrievals.

    Parameters
    ----------
    proftype : int
        Profile type selector:
        - 1        : 13 spline interpolation from coarse T-P profile
        - 2        : Madhusudhan & Seager 2009 parameterised profile, no inversion (a1, a2, P1, P3, T3)
        - 3        : Madhusudhan & Seager 2009 with an inversion (a1, a2, P1, P2, P3, T3)
        - 4        : Zhang+ 2023 profile, fitting d(lnT)/d(lnP) gradients at specified pressure layers
        - 7        : Mollière / petitRADTRANS hybrid radiative-convective profile
        - 9        : User input T-P profile
    coarsePress : ndarray
        Coarse pressure grid (used only for proftype 1, 4, or 9).
    press : ndarray
        Fine pressure grid on which the temperature profile is returned.
        Must be strictly positive and monotonic.
    intemp : ndarray
        Parameter vector defining the temperature profile. Interpretation depends
        on `proftype` (see code branches for exact ordering).

    Returns
    -------
    temp : ndarray
        Temperature profile on the fine `press` grid (K), floored at 100 K.
        Profiles other than type 4 are also capped at 4000 K.

    Notes
    -----
    - Final temperatures are smoothed with a 5-layer Gaussian kernel.
    - Temperatures are floored at 100 K and, except for type 4, capped at
      4000 K. Type 4's upper temperature bound is enforced by the retrieval prior.
    - Several optional diagnostics issue warnings when parameters fall outside
      typical physical ranges.
    """

    temp = np.zeros_like(press)
    if (proftype == 1 or proftype == 9):
        # interp temp onto finer grid coarsePress => press
        # spline fit with max smoothing
        tfit = sp.interpolate.splrep(np.log10(coarsePress),intemp,s=0)
        # we'll take the abs value to avoid negative T
        temp1 = np.asfortranarray(np.abs(sp.interpolate.splev(np.log10(press),tfit,der=0)),dtype='d')
        
        #tfit = sp.interpolate.UnivariateSpline(np.log10(coarsePress),intemp,k=2,s=0)
        #temp = tfit(np.log10(press))
        
                    
    elif (proftype == 2):
        # unpact the parameters
        beta = 0.5
        P0 = press[0]
        #  We can either have T0 or T3 as a parameter. We're taking T3
        a1, a2, logP1,logP3,T3 = intemp[0:5]

        P1 = 10.**logP1
        P3 = 10.**logP3


        # set T1 from T3
        T1 = T3 - (np.log(P3/P1) / a2)**(1/beta)
    
        # Set T0 from T1
        T0 = T1 - ((np.log(P1/P0) / a1)**(1/beta))

         
        
        for i in range(0,press.size):
            if (press[i] < P1):
                temp[i] = T0 + (np.log(press[i] / P0) / a1)**(1/beta)
            elif (press[i] >= P1 and press[i] < P3):
                temp[i] = T1 + (np.log(press[i] / P1) / a2)**(1/beta)
            elif (press[i] >= P3):
                temp[i] = T3

        # then smooth with 5 layer box car
        temp1 = convolve(temp,Gaussian1DKernel(5),boundary='extend')
 
    elif (proftype == 3):
        # unpact the parameters
        beta = 0.5
        P0 = press[0]
        #  We can either have T0 or T3 as a parameter. We're taking T3
        a1, a2, logP1,logP2,logP3,T3 = intemp[0:6]

        P1 = 10.**logP1
        P2 = 10.**logP2
        P3 = 10.**logP3
        
        # set up Ts at boundaries from continuity

        T2 = T3 - (np.log(P3/P2) / a2)**(1/beta)
        T1 = T2 + (np.log(P1/P2) / a2)**(1/beta)
        T0 = T1 - (np.log(P1/P0) / a1)**(1/beta)

        for i in range(0,press.size):
            if (press[i] < P1):
                temp[i] = T0 + (np.log(press[i] / P0) / a1)**(1/beta)
            elif (press[i] >= P1 and press[i] < P3):
                temp[i] = T2 + (np.log(press[i] / P2) / a2)**(1/beta)
            elif (press[i] >= P3):
                temp[i] = T3

        # then smooth with 5 layer box car 
        temp1 = convolve(temp,Gaussian1DKernel(5),boundary='extend')
 
    elif (proftype == 4):
        #Start building Zhang+2023

        # Use the model grid bounds (press = 10**logfinePress) for every knot.
        p_use_sub = press
        num_sub = len(press)
        log_layer_pressures = np.linspace(np.log10(press[0]), np.log10(press[-1]), len(coarsePress))

        #Set up parameters from bottom to top
        T1 = intemp[0]
        # Parameters run bottom to top; interpolation knots run top to bottom.
        dtdp = intemp[1:][::-1]

        # Quadratic interpolation between the gradient knots in log pressure.
        interp_func = interpolate.interp1d(log_layer_pressures, dtdp,'quadratic')
        pt_slopes_sub = interp_func(np.log10(p_use_sub))
        #Interpolate this onto the finer grid
        #org top to bottom
        # dtdp_fine = interp_func(press_zhang)
        temperatures_sub = np.ones(num_sub) * np.nan
        # Anchor Tbottom at the deepest model pressure.
        temperatures_sub[-1] = T1


        # temp_zhang[-1] = T1
        #bottom to top aka end to beginning of array
        for j in range(1,num_sub):
            temperatures_sub[-1-j] = np.exp(np.log(temperatures_sub[-j])-pt_slopes_sub[-j]* (np.log(p_use_sub[-j])-np.log(p_use_sub[-1-j])))

        temperatures = temperatures_sub

        # then smooth with 5 layer box car 
        temp1 = convolve(temperatures,Gaussian1DKernel(5),boundary='extend')
        # temp1 = temp


    elif (proftype == 7):
        # this is Molliere's hybrid profile, hacked by Michelle Colantoni from
        # petitRadTran. But, using dry adiabat for H2/He atmosphere
        # a few variable names changed by BB, and a bit of restructuring
        # https://gitlab.com/mauricemolli/petitRADTRANS/-/blob/master/petitRADTRANS/physics.py ref:PT_ret_model

        """
        args:      
        T3 : np.array([t1, t2, t3])           
        temperature points to be added on top radiative Eddington structure (above tau = 0.1). 
        Use spline interpolation, t1 < t2 < t3 < tconnect as prior.      
        
        delta : float  [0,0.1]       proportionality factor in tau = delta * press_cgs**alpha  #kappa/grav replaced by delta   kth ～(10^-2,10^-3) [cm^2g-1] g [cm s^-2] 1e4
        alpha : float  [1,2]         power law index in tau = delta * press_cgs**alpha  For the tau model: use proximity to kappa_rosseland photosphere  as prior. parameters['alpha'] = Parameter('alpha', False, value = 1.70)
        tint : float                 internal temperature of the Eddington model
        """
        # unpack the intemp parameters
        Tint,alpha,lndelta,T1,T2,T3 = intemp[0:6]

        delta=np.exp(lndelta)
        
        n=len(press)

        # convert pressure to tau using free parameters alpha, delta
        tau=delta*(press)**alpha

        # Get the ratio of specific heats for the dry adiabat
        cp = 0.84*14.32 + 0.16*5.19
        cv = 0.84*10.16 + 0.16*3.12
        gamma=cp/cv

        # first the get T for top layers (stratosphere) where tau < 0.1
        Tconnect = (((3/4) * Tint**4) * ((2/3) + (0.1)))**(1/4)
        t_support=np.array([T1, T2, T3, Tconnect])
        Pstrat = ((0.1/delta)**(1/alpha))
        # prevent cubic spline fart due to decreasing values in P 
        if (Pstrat < press[0]):
            Pstrat = press[1]
        support_points=np.linspace(np.log10(press[0]), np.log10(Pstrat),4) 
        values=interpolate.CubicSpline(support_points, t_support) # fit it in log10(P)
        toplayers = np.where(press <= Pstrat)

        temp[toplayers] = values(np.log10(press[toplayers]))
        # Now get the temperature in the radiative zone, following eddington

        T_edd=(((3/4)*Tint**4)*((2/3)+(tau)))**(1/4)

        # set all temps deeper that Pstrat to T_edd, before replacing with
        # adiabat below RCbound
        Tedd_top = toplayers[-1][-1]
        temp[Tedd_top:] = T_edd[Tedd_top:]


        # Now get the boundary where the radiative gradient exceeds the adiabat

        nabla_ad=(gamma-1)/gamma
        nabla_rad = np.diff(np.log(T_edd))/np.diff(np.log(press))
        convtest = np.any(np.where(nabla_rad >= nabla_ad))

        # Now get temperatures on the adiabat from RC boundary downwards
        if convtest:            
            RCbound = np.where(nabla_rad >= nabla_ad)[0][0]
            temp[RCbound:] = temp[RCbound]*(press[RCbound:]/press[RCbound])**((gamma-1)/gamma)
        #   print(press[RCbound])
        #else:
        #    print("no RC bound")
                
        # weed out any temperatures that are above our opacity tables 
        # temp2 = np.where(temp < 6000., temp, 6000.)

        temp2 = np.where(temp < 4000., temp, 4000.)
                        
        # finally smooth with a 5 layer boxcar
        temp1 = convolve(temp2,Gaussian1DKernel(5),boundary='extend')

    # weed out any negative temperatures
    # temp = np.where(temp1 > 10., temp1, 10.)
    temp = np.where(temp1 > 100, temp1, 100)
    if proftype != 4:
        temp = np.where(temp < 4000., temp, 4000.)

    return temp
