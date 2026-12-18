#!/usr/bin/env python


""" Module of bits to define Instrument, ModelConfig, IOConfig and Retrieval_params class"""

import numpy as np
from forward_model.build import ciamod
import os
import gc
import sys
import pickle
from scipy import interpolate
from scipy.interpolate import interp1d
from scipy.interpolate import InterpolatedUnivariateSpline
import TPmod
from collections import namedtuple
from pathlib import Path
import h5py
import settings
from collections import defaultdict
import re
import emcee
import warnings
import h5py

_DATA_DIR = Path(__file__).resolve().parent / "data"

__author__ = "Fei Wang"
__copyright__ = "Copyright 2024 - Fei Wang"
__credits__ = ["Fei Wang", "Ben Burningham"]
__license__ = "GPL"
__version__ = "0.2"  
__maintainer__ = ""
__email__ = ""
__status__ = "Development"



def nearest_indices(sorted_wl, wl):
    """Index into sorted_wl (ascending) of the value nearest each wl."""
    if len(sorted_wl) == 1:
        return np.zeros(np.shape(wl), dtype=int)
    i = np.clip(np.searchsorted(sorted_wl, wl), 1, len(sorted_wl) - 1)
    left = sorted_wl[i - 1]
    right = sorted_wl[i]
    return np.where(np.abs(wl - left) <= np.abs(right - wl), i - 1, i)


class Instrument:
    """
    A class to represent an instrument object.
    
    Parameters
    ----------
    data : str
        observational data
    R_file : float
        Spectral resolution  file
    wavelength_range : float
        Maximum wavelength (um)
    R_file : str
        path to the R vs wl file
    
    Methods
    -------
    instrument_dic_gen()
    load_R_file(): 
        loads the R vs wl file
    """
    
    def __init__(self, wavelength_range=None, R_file=None,obspec=None, fwhm=None):
        self.wavelength_range = wavelength_range
        self.R_file = R_file
        self.R_data = None
        self.R = None
        self.wl = None
        self.logf_flag = None
        self.scales = None
        self.conv_mode = None
        self.obspec = obspec
        self.obs_wl = None
        self.R_interp = None
        self.fwhm  = fwhm 
        
        # only load R if the user provides it
        if R_file:
            self.load_R_file()

        self.dictionary = self.instrument_dic_gen()

#     @classmethod 

    def load_R_file(self):
        """
        loads the R(first column) vs wl (second column) vs flag for tolerance param (third column) 
        vs scales flag (fourth column) vs convolution mode(fifth column) txt file if provided
        """
        try:
            data = np.loadtxt(self.R_file)
            self.R = data[:,0]
            self.wl = data[:,1]
            self.logf_flag = data[:,2]
            self.scales = data[:,3]
            self.conv_mode = data[:,4] if data.shape[1] > 4 else None
            self.R_data = {'R': self.R, 'wl': self.wl, 'logf_flag': self.logf_flag, 'scales': self.scales, 'conv_mode':self.conv_mode}


            # Put everything on the observed wavelengths: R is interpolated
            # linearly; the flags (and conv_mode) take the value of the
            # nearest R-file wavelength, so the R-file need not have one row
            # per observed point.
            self.obs_wl = self.obspec[0, :]
            order = np.argsort(self.wl, kind="stable")
            file_wl = self.wl[order]
            self.R_interp = np.interp(self.obs_wl, file_wl, self.R[order])
            nearest = order[nearest_indices(file_wl, self.obs_wl)]
            file_logf, file_scales = self.logf_flag, self.scales
            self.logf_flag = file_logf[nearest]
            self.scales = file_scales[nearest]
            if self.conv_mode is not None:
                self.conv_mode = self.conv_mode[nearest]
            self.R= self.R_interp
            self.wl = self.obs_wl

            for label, file_flags, obs_flags in (
                    ("logf_flag", file_logf, self.logf_flag),
                    ("scales", file_scales, self.scales)):
                missing = np.setdiff1d(np.unique(file_flags), obs_flags)
                if missing.size:
                    warnings.warn(
                        f"R-file {self.R_file}: {label} value(s) "
                        f"{missing.tolist()} cover no observed data points.")
            
        except Exception as e:
            print(f'no such file: {e}')

    def instrument_dic_gen(self):
        """
        Initialize telescope object using current parameters.
        """
        return {
            'params': {
                'wavelength_range': self.wavelength_range,
                'R_file': self.R_file,
                'R_data': self.R_data,
                 'fwhm': self.fwhm
            }
        }

    def __str__(self):
        string = 'Instrument: \n------------\n' +\
            '- wavelength_range : ' + "%s" % (self.wavelength_range) + '\n' +\
            '- R_file : ' + "%s" % (self.R_file) + '\n' +\
            '- R_data : ' + "%s" % (self.R_data) + ' \n'+\
            '- fwhm : ' + "%s" % (self.fwhm) + '\n'
        return string



class ModelConfig:
    """
    A class to represent a model configuration object.

    Parameters
    ----------
    samplemode: str
        The samplemode to use for parameter generation ('mcmc', 'multinest' or 'nautilus')
    use_disort : int, optional
        Use DISORT flag (default: 0)
    gas_parameter_sharing : dict, optional
        Maps p_ref or alpha to follower-to-source gas mappings, for example
        {'p_ref': {'co': 'h2o', 'iso_12C1H4': 'h2o'}}. The source owns the
        initialization and prior; only one parameter is sampled. Requires
        free chemistry and non-uniform gases. Chains and cycles are rejected.
    do_fudge : int, optional
        Do fudge factor flag (default: 0)
    malk : int, optional
        Alkali metals flag (default: 0)
    mch4 : int, optional
        Methane flag (default: 0)
    do_bff : int, optional
        Do BFF flag (default: 1)
    fresh : int, optional
        Fresh start flag (default: 0)
        1 indicates continue from previous run 
    xpath : str, optional
        Path to line lists (default: "../Linelists/")
    xlist : str, optional
        Line list file (default: "gaslistRox.dat")
    cia_path : str, optional
        CIA data file (default: the bundled data/CIA_DS_aug_2015.dat)
    chem_eq_table_path : str, optional
        Chemical equilibrium table (default: the bundled data/chem_eq_tables_P3K.pic)
    dist : float, optional
        Distance parameter (default: None)
    pfile : str, optional
        Pt file (default: None)

    Methods
    -------
    model_normal_dic_gen()
        Initialize normal model configuration dictionary.
    model_sampling_dic_gen()
        Initialize model configuration dictionary based on the specified method.
    update_dictionary()
        Update the model configuration dictionary with the current attributes.
    """

    def __init__(self, samplemode, do_fudge, use_disort=0, malk=0, mch4=0, do_bff=1, fresh=0,cloudpath=None,xpath="../Linelists/", xlist=None, dist=None, pfile="data/LSR1835_eqpt.dat",do_scales=True,do_shift=True,do_conv=True,cia_path=str(_DATA_DIR / "CIA_DS_aug_2015.dat"),chem_eq_table_path=str(_DATA_DIR / "chem_eq_tables_P3K.pic")):
        self.samplemode = samplemode
        self.use_disort = use_disort
        self.do_fudge = do_fudge
        self.malk = malk
        self.mch4 = mch4
        self.do_bff = do_bff
        self.fresh = fresh
        self.xpath = xpath
        self.xlist = xlist
        self.cia_path = cia_path
        self.chem_eq_table_path = chem_eq_table_path
        self.cloudpath = cloudpath
        self.do_scales=do_scales
        self.do_shift=do_shift
        self.do_conv=do_conv
        
        
        self.dist = dist
        self.dist_err = 0
        self.pfile = pfile
        
        # Default MCMC parameters
        self.nwalkers = None
        self.nburn = 10000
        self.niter = 30000

        # Default MultiNest parameters
        self.LogLikelihood = None
        self.Prior = None
        self.ndim = None
        self.nparam= None
        self.n_clustering_params = None
        self.wrapped_params = None
        self.importance_nested_sampling = True
        self.multimodal = True
        self.const_efficiency_mode = False
        self.n_live_points = 400
        self.evidence_tolerance = 0.5
        self.sampling_efficiency = 0.8
        self.n_iter_before_update = 100
        self.null_log_evidence = -1.e90
        self.max_modes = 100
        self.mode_tolerance = -1.e90
        self.outputfiles_basename = ''
        self.seed = -1
        self.verbose = True
        self.resume = True
        self.context = 0
        self.write_output = True
        self.log_zero = -1.e100
        self.max_iter = 0
        self.init_MPI = False
        self.dump_callback = None

        # Default nautilus parameters (nautilus-sampler docs). resume and
        # verbose above are shared with nautilus.
        self.n_live = 2000
        self.n_batch = None  # None: smallest multiple of the MPI worker count >= 100
        self.n_networks = 4
        self.f_live = 0.01
        self.n_eff = 10000
        self.discard_exploration = True  # needed for unbiased posterior and evidence

        self.dictionary_normal = self.model_normal_dic_gen()
        self.dictionary_sampling = self.model_sampling_dic_gen()

    def model_normal_dic_gen(self):
        """
        Initialize normal model configuration dictionary.
        """
        return {
            'params': {
                'use_disort': self.use_disort,
                'do_fudge': self.do_fudge,
                'malk': self.malk,
                'mch4': self.mch4,
                'do_bff': self.do_bff,
                'fresh': self.fresh,
                'xpath': self.xpath,
                'xlist': self.xlist,
                'cia_path': self.cia_path,
                'chem_eq_table_path': self.chem_eq_table_path,
                'dist': self.dist,
                'pfile': self.pfile,
                'cloudpath':self.cloudpath,
                'do_scales':self.do_scales,
                'do_shift':self.do_shift,
                'do_conv':self.do_conv
            }
        }

    def model_sampling_dic_gen(self):
        """
        Initialize model configuration dictionary based on the specified method.
        """
        if self.samplemode.lower() == 'mcmc':
            return {
                'params': {
                    'ndim': self.ndim,
                    'nwalkers': self.nwalkers,
                    'nburn': self.nburn,
                    'niter': self.niter
                }
            }
        elif self.samplemode.lower() == 'multinest':
            return {
                'LogLikelihood': self.LogLikelihood,
                'Prior': self.Prior,
                'ndim': self.ndim,
                'nparam': self.nparam,
                'n_clustering_params': self.n_clustering_params,
                'wrapped_params': self.wrapped_params,
                'importance_nested_sampling': self.importance_nested_sampling,
                'multimodal': self.multimodal,
                'const_efficiency_mode': self.const_efficiency_mode,
                'n_live_points': self.n_live_points,
                'evidence_tolerance': self.evidence_tolerance,
                'sampling_efficiency': self.sampling_efficiency,
                'n_iter_before_update': self.n_iter_before_update,
                'null_log_evidence': self.null_log_evidence,
                'max_modes': self.max_modes,
                'mode_tolerance': self.mode_tolerance,
                'outputfiles_basename': self.outputfiles_basename,
                'seed': self.seed,
                'verbose': self.verbose,
                'resume': self.resume,
                'context': self.context,
                'write_output': self.write_output,
                'log_zero': self.log_zero,
                'max_iter': self.max_iter,
                'init_MPI': self.init_MPI,
                'dump_callback': self.dump_callback
            }
        elif self.samplemode.lower() == 'nautilus':
            return {
                'ndim': self.ndim,
                'n_live': self.n_live,
                'n_batch': self.n_batch,
                'n_networks': self.n_networks,
                'f_live': self.f_live,
                'n_eff': self.n_eff,
                'discard_exploration': self.discard_exploration,
                'resume': self.resume,
                'verbose': self.verbose
            }
        else:
            raise ValueError("Unsupported samplemode. Please choose 'mcmc', 'multinest' or 'nautilus'.")

    def update_dictionary(self):
        """Update the model configuration dictionary with the current attributes."""
        self.dictionary_normal = self.model_normal_dic_gen()
        self.dictionary_sampling = self.model_sampling_dic_gen()

    def __str__(self):
        base_info = (
            f"ModelConfig: \n------------\n"
            f"- use_disort : {self.use_disort}\n"
            f"- do_fudge : {self.do_fudge}\n"
            f"- malk : {self.malk}\n"
            f"- mch4 : {self.mch4}\n"
            f"- do_bff : {self.do_bff}\n"
            f"- fresh : {self.fresh}\n"
            f"- xpath : {self.xpath}\n"
            f"- xlist : {self.xlist}\n"
            f"- cia_path : {self.cia_path}\n"
            f"- chem_eq_table_path : {self.chem_eq_table_path}\n"
            f"- dist : {self.dist}\n"
            f"- pfile : {self.pfile}\n"
            f"- cloudpath : {self.cloudpath}\n"
            f"- do_scales : {self.do_scales}\n"
            f"- do_shift : {self.do_shift}\n"
            f"- do_conv : {self.do_conv}\n"
            f"\n"
        )
        if self.samplemode.lower() == 'mcmc':
            samplemode_info = (
                f"(MCMC): \n------------\n"
                f"- ndim : {self.ndim}\n"
                f"- nwalkers : {self.nwalkers}\n"
                f"- nburn : {self.nburn}\n"
                f"- niter : {self.niter}\n"
            )
        elif self.samplemode.lower() == 'multinest':
            samplemode_info = (
                f"PyMultiNest: \n----------------------\n"
                f"- LogLikelihood: {self.LogLikelihood} \n"
                f"- Prior: {self.Prior} \n"
                f"- ndim: {self.ndim} \n"
                f"- nparam: {self.nparam}\n"
                f"- n_clustering_params: {self.n_clustering_params}\n"
                f"- wrapped_params: {self.wrapped_params}\n"
                f"- importance_nested_sampling: {self.importance_nested_sampling}\n"
                f"- multimodal: {self.multimodal}\n"
                f"- const_efficiency_mode: {self.const_efficiency_mode}\n"
                f"- n_live_points: {self.n_live_points}\n"
                f"- evidence_tolerance: {self.evidence_tolerance}\n"
                f"- sampling_efficiency: {self.sampling_efficiency}\n"
                f"- n_iter_before_update: {self.n_iter_before_update}\n"
                f"- null_log_evidence: {self.null_log_evidence}\n"
                f"- max_modes: {self.max_modes}\n"
                f"- mode_tolerance: {self.mode_tolerance}\n"
                f"- outputfiles_basename: {self.outputfiles_basename}\n"
                f"- seed: {self.seed}\n"
                f"- verbose: {self.verbose}\n"
                f"- resume: {self.resume}\n"
                f"- context: {self.context}\n"
                f"- write_output: {self.write_output}\n"
                f"- log_zero: {self.log_zero}\n"
                f"- max_iter: {self.max_iter}\n"
                f"- init_MPI: {self.init_MPI}\n"
                f"- dump_callback: {self.dump_callback}\n"
            )
        elif self.samplemode.lower() == 'nautilus':
            samplemode_info = (
                f"nautilus: \n----------------------\n"
                f"- ndim: {self.ndim} \n"
                f"- n_live: {self.n_live}\n"
                f"- n_batch: {self.n_batch}\n"
                f"- n_networks: {self.n_networks}\n"
                f"- f_live: {self.f_live}\n"
                f"- n_eff: {self.n_eff}\n"
                f"- discard_exploration: {self.discard_exploration}\n"
                f"- resume: {self.resume}\n"
                f"- verbose: {self.verbose}\n"
            )
        return base_info + samplemode_info


    
class IOConfig:
    """
    A class to represent an IO configuration object.
    
    Parameters
    ----------
    runname : str, optional
        Name of the run (default: 'retrieval')
    outdir : str, optional
        Output directory (default: None)
    finalout : str, optional
        Final output file (default: None)
    chaindump : int, optional
        Chain dump flag (default: 0)
    picdump : int, optional
        Picdump flag (default: 0)
    statfile : str, optional
        status file (default: None)
    rfile : str, optional
        runtimes file (default: None)
    runtest : int, optional
        Run test flag (default: 1)
    make_arg_pickle : int, optional
        Make argument pickle flag (default: 2)
    
    Methods
    -------
    IO_config_dic_gen()
        Initialize IO configuration dictionary.
    update_dictionary()
        Update the model configuration dictionary with the current attributes.
    """

    def __init__(self, runname='retrieval', outdir=None, finalout=None, chaindump=0, picdump=0, statfile=None, rfile=None, runtest=1, make_arg_pickle=2):
        self.runname = runname
        self.outdir = outdir
        self.finalout = finalout
        self.chaindump = chaindump
        self.picdump = picdump
        self.statfile = statfile
        self.rfile = rfile
        self.runtest = runtest
        self.make_arg_pickle = make_arg_pickle
        self.dictionary = self.IO_config_dic_gen()
        self.update_dictionary()

    def IO_config_dic_gen(self):
        """
        Initialize IO configuration dictionary.
        """
        return {
            'params': {
                'runname': self.runname,
                'outdir': self.outdir,
                'finalout': self.runname + ".pk1",
                'chaindump': self.runname + "_last_nc.pic",
                'picdump': self.runname + "_snapshot.pic",
                'statfile': "status_ball_" + self.runname + ".txt",
                'rfile':  "runtimes_" + self.runname + ".dat",
                'runtest': self.runtest,
                'make_arg_pickle': self.make_arg_pickle
            }
        }
    
    def update_dictionary(self):
        """
        Update the model configuration dictionary with the current attributes.
        """
        config_dict = self.IO_config_dic_gen()
        self.runname = config_dict['params']['runname']
        self.finalout = config_dict['params']['finalout']
        self.chaindump = config_dict['params']['chaindump']
        self.picdump = config_dict['params']['picdump']
        self.statfile = config_dict['params']['statfile']
        self.rfile = config_dict['params']['rfile']
        self.dictionary = config_dict

    def __str__(self):
        params = self.dictionary['params']
        return (
            f"IOConfig: \n------------\n"
            f"- runname : {params['runname']}\n"
            f"- outdir : {params['outdir'] if params['outdir'] is not None else 'N/A'}\n"
            f"- finalout : {params['finalout']}\n"
            f"- chaindump : {params['chaindump']}\n"
            f"- picdump : {params['picdump']}\n"
            f"- statfile : {params['statfile']}\n"
            f"- rfile : {params['rfile']}\n"
            f"- runtest : {params['runtest']}\n"
            f"- make_arg_pickle : {params['make_arg_pickle']}\n"
        )




cloud_dic = {
    "Al2O3": 1,
    "Fe": 2,
    "H2O": 3,
    "Mg2SiO4": 4,
    "MgSiO3": 5,
    "Mg2SiO4rich": 6,
    "NH3": 7,
    "MgSiO3Cry": 8,
    "Fe2O3_WS15": 9,
    "Mg2SiO4Cry": 10,
    "MgSiO3Cry_s2": 11,
    "SiO2_WS15": 12,
    "MgAl2O4_WS15": 13,
    "TiO2_WS15": 14,
    "Na2S": 15,
    "CaTiO3": 16,
    "MnS-newIR": 17,
    "KCl": 18,
    "ZnS": 19,
    "SiO": 20,
    "mixto": 99
}

PTYPE_LIST = [1,
              2,
              3,
              4,
              7,
              9]

class Retrieval_params:
    """
    A class to represent retrieval parameters for atmospheric retrieval.

    Parameters
    ----------
    chemeq : int
        A flag to determine if chemical equilibrium is considered (1) or not (0).
    gaslist : list of str
        List of gas names.
    gastype_list : list of str
        List of gas types, corresponding to the gas names in gaslist. ``N``
        selects the standard non-uniform profile and ``I`` selects the inverted
        non-uniform profile; both use log_abund, p_ref, and alpha parameters.
    do_fudge : int, optional
        Flag indicating whether to apply tolerance_parameter to the data.
        Enables retrieval of an additional error-inflation term that is added to the observational variance
        in the likelihood, accounting for underestimated uncertainties and/or residual model–data scatter. 
    ptype : int
        Type of pressure-temperature profile.
    do_clouds : int, optional
        Flag indicating whether to include cloud parameters in the retrieval. 
        - 1: Include clouds.
    npatches : int, optional
        Number of patches for cloud distribution. 
    cloudname : list of str
        List of cloud names.
    cloudpatch_index : list of int, optional
        Indexes for `cloudname` corresponding to which cloud patches 
    particle_dis : str, optional
        Distribution type for particles in the cloud. Default is None.
        E.g., 'log_normal', 'hansen', etc.
        only used when include Mie cloud.
    instrument : Instrument
        Instance of Instrument class.
    vrad : bool
        Flag indicating whether to apply vrad to do doppler shift to spectral lines
        -default False
    vsini : bool
        Flag indicating whether to apply rotationally broaden to modelspec
        -default False
    fwhm : float, optional
        Full width at half maximum of the spectral lines. 
    num_coarsePress : int, optional
        Used for profile types 1, 4, or 9. Specifies at how many pressure
        levels to interpolate a spline (ptype 1 or 9), or at how many levels
        to fit the dlnT/dlnP gradient (ptype 4).
    num_finePress : int, optional
        Number of layers to build the fine pressure grid with, on which
        temperature is returned.
    
    Methods
    -------
    gas_dic_gen(gasname, gastype):
        Generates dictionary for gas parameters.
    pt_dic_gen(ptype):
        Generates dictionary for pressure-temperature profile parameters.
    cloud_dic_gen(cloudname, cloudspecies=None, docloud=None):
        Generates dictionary for cloud parameters.
    refinement_params_dic_gen(ndata):
        Generates dictionary for additional parameters.
    gas_allparams_gen(chemeq, gaslist, gastype_list):
        Generates dictionary for all gas parameters.
    cloud_allparams_gen(cloudname):
        Generates dictionary for all cloud parameters.
    retrieval_para_dic_gen(chemeq, gaslist, gastype_list, ndata, ptype, cloudname):
        Generates the complete dictionary for retrieval parameters.
    __str__():
        String representation of the class instance.
    """
    
    def __init__(self, 
                 samplemode,
                 chemeq=None, 
                 gaslist=None, 
                 gastype_list=None,
                 do_fudge=1,
                 ptype=None,
                 do_clouds=1,
                 npatches=None,
                 cloud_name=None,
                 cloud_type=None,
                 cloudpatch_index=None,
                 particle_dis=None, 
                 instrument=None,
                 vrad=False,
                 vsini=False,
                 fwhm=None,
                 num_coarsePress = None,
                 num_finePress = None,
                 gas_parameter_sharing=None):

        
        self.samplemode = samplemode
        self.chemeq = chemeq
        self.gaslist = gaslist
        self.gastype_list = gastype_list
        self.fwhm = fwhm
        self.do_fudge = do_fudge

        if ptype in PTYPE_LIST:
            self.ptype = ptype
        else:
            raise ValueError(f"Input profile type is not known. Select either 1, 2, 3, 4, 7, or 9.")

        if (num_finePress is not None) and (num_finePress > 1000):
            raise ValueError(f"Number of user-specified layers greater than maximum number of pressure layers specified\
                             in forward_model/sizes_mod.f90 (1000 layers). Either specify less layers or modify the .f90 file and recompile.")

        # Set default num_coarsePress and num_finePress depending on chosen profile type
        if self.ptype == 4 and num_coarsePress == None and num_finePress == None:
            self.num_coarsePress = 6
            self.num_finePress = 100

        elif num_coarsePress == None and num_finePress == None:
            self.num_coarsePress = 13
            self.num_finePress = 64

        elif num_coarsePress == None:
            if self.ptype == 4:
                self.num_coarsePress = 6
            else:
                self.num_coarsePress = 13
            self.num_finePress = num_finePress

        elif num_finePress == None:
            if self.ptype == 4:
                self.num_finePress = 100
            else:
                self.num_finePress = 64
            self.num_coarsePress = num_coarsePress

        else:
            self.num_coarsePress = num_coarsePress
            self.num_finePress = num_finePress

        if self.ptype == 4 and self.num_finePress < 100:
            raise ValueError(f"Fine pressure grid must have at least 100 points for the Zhang+2023 profile")

        self.do_clouds = do_clouds
        self.cloud_name = cloud_name
        self.cloud_type = cloud_type
        
        self.cloudpatch_index=cloudpatch_index
        self.particle_dis=particle_dis
        self.instrument=instrument
        self.vrad=vrad
        self.vsini=vsini
        
        self.dictionary = self.retrieval_para_dic_gen(chemeq, gaslist, gastype_list,fwhm,do_fudge, ptype,self.num_coarsePress,self.num_finePress,do_clouds,npatches,cloud_name,cloud_type,cloudpatch_index,particle_dis)
        if gas_parameter_sharing:
            if chemeq != 0:
                raise ValueError("Gas parameter sharing requires free chemistry (chemeq=0).")
            for parameter, sources in gas_parameter_sharing.items():
                if parameter not in ('p_ref', 'alpha'):
                    raise ValueError("Only p_ref and alpha can be shared between gases.")
                for gas, source in sources.items():
                    for member in (gas, source):
                        if member not in self.dictionary['gas'] or parameter not in self.dictionary['gas'][member]['params']:
                            raise ValueError(f"Gas {member!r} has no {parameter!r} parameter to share.")
                    if gas == source or source in sources:
                        raise ValueError("Sharing must point directly to an independent source gas; chains and cycles are not supported.")
            self.dictionary['gas_parameter_sharing'] = {
                parameter: dict(sources)
                for parameter, sources in gas_parameter_sharing.items()
            }

        
        
        
    def gas_dic_gen(self,gasname,gastype):
        
        dictionary = {}
        if gastype=='U':

            dictionary[gasname]={
                'gastype':gastype,
                'params':{'log_abund':
                           {'initialization':None,
                            'MC_init_dis':['normal',-4.0,0.5],
                            'MC_prior_range':[-12,0],
                            'Multinest_prior':['centered_log_abund',-12]}
                         }}

        elif gastype in ('N', 'I'):

            dictionary[gasname]={
                'gastype':gastype,
                'params':{'log_abund':
                           {'initialization':None,
                            'MC_init_dis':['normal',-4.0,0.5],
                            'MC_prior_range':[-12,0],
                            'Multinest_prior':['centered_log_abund',-12]},

                           "p_ref": 
                            {'initialization':None,
                             'MC_init_dis':['normal',-1,0.2],
                             'MC_prior_range':[-4,2.4],
                             'Multinest_prior':None
                            },

                           "alpha":
                            {'initialization':None,
                             'MC_init_dis':['uniform',-5,5],
                             'MC_prior_range':[-5,5],
                             'Multinest_prior':['uniform',-5,5]}    
                           }}
        return dictionary
            
    
    
    
    def pt_dic_gen(self,ptype, num_coarsePress, num_finePress):
        dictionary = {}

        if ptype==1:
            dictionary={
                'ptype':ptype,
                'params':{'gamma':
                           {'initialization':None,
                            'MC_init_dis':['normal',50,1],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':['uniform',0,5000]}
                            }}
            
            for i in range(num_coarsePress):
                dictionary['params']["T_%d" % (i+1)] = {
                    'initialization': None,
                    'MC_init_dis':['normal',500, 50],
                    'MC_prior_range':[0,5000],
                    'Multinest_prior': ['uniform', 1,4000]}
            


        elif ptype==2:

            dictionary={
                'ptype':ptype,
                'params':{'alpha1':
                           {'initialization':None,
                            'MC_init_dis':['normal',0.2,0.1],
                            'MC_prior_range':[0,1],
                            'Multinest_prior':['uniform',0.25, 0.5]},

                          'alpha2':
                           {'initialization':None,
                            'MC_init_dis':['normal',0.18,0.05],
                            'MC_prior_range':[0,1],
                            'Multinest_prior':['uniform',0.1, 0.2]},

                          'logP1':
                           {'initialization':None,
                            'MC_init_dis':['normal',-1,0.2],
                            'MC_prior_range':[-4,2.4],
                            'Multinest_prior':None},

                          'logP3':
                           {'initialization':None,
                            'MC_init_dis':['normal',2,0.2],
                            'MC_prior_range':[-4,2.4],
                            'Multinest_prior':None},

                          'T3':
                           {'initialization':None,
                            'MC_init_dis':['normal',3600,500],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':['uniform',1500,4500]}
                         }}
        elif ptype==3:

            dictionary={
                'ptype':ptype,
                'params':{'alpha1':
                           {'initialization':None,
                            'MC_init_dis':['normal',0.2,0.1],
                            'MC_prior_range':[0,1],
                            'Multinest_prior':['uniform', 0.25, 0.5]},

                          'alpha2':
                           {'initialization':None,
                            'MC_init_dis':['normal',0.18,0.05],
                            'MC_prior_range':[0,1],
                            'Multinest_prior':['uniform',0, 0.01]},

                          'logP1':
                           {'initialization':None,
                            'MC_init_dis':['normal',-1,0.2],
                            'MC_prior_range':[-4,2.4],
                            'Multinest_prior':None},

                          'logP2':
                           {'initialization':None,
                            'MC_init_dis':['normal',0.1,0.2],
                            'MC_prior_range':[-4,2.4],
                            'Multinest_prior':None},

                          'logP3':
                           {'initialization':None,    
                            'MC_init_dis':['normal',2,0.2],
                            'MC_prior_range':[-4,2.4],
                            'Multinest_prior':None},

                          'T3':
                           {'initialization':None,    
                            'MC_init_dis':['normal',3600,500],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':['uniform',1500,4500]}
                         }}

        elif ptype==4:
            # dTdP1 is deepest; TPmod spaces knots over the fine-grid bounds.
            if num_coarsePress == 6:
                dictionary={
                    'ptype':ptype,
                    'params':{'Tbottom':
                            {'initialization':None,
                                'MC_init_dis':['uniform',2000,10000],
                                'MC_prior_range':[2000,10000],
                                'Multinest_prior':['uniform',2000,10000]},

                              'dTdP1':
                               {'initialization':None,
                                'MC_init_dis':['truncated_gaussian',0.25,0.025],
                                'MC_prior_range':[3,3],
                                'Multinest_prior':['truncated_gaussian',0.25,0.025,3,3]},

                            'dTdP2':
                               {'initialization':None,
                                'MC_init_dis':['truncated_gaussian',0.25,0.045],
                                'MC_prior_range':[3,3],
                                'Multinest_prior':['truncated_gaussian',0.25,0.045,3,3]},

                            'dTdP3':
                               {'initialization':None,
                                'MC_init_dis':['truncated_gaussian',0.26,0.05],
                                'MC_prior_range':[3,3],
                                'Multinest_prior':['truncated_gaussian',0.26,0.05,3,3]},

                            'dTdP4':
                               {'initialization':None,
                                'MC_init_dis':['truncated_gaussian',0.2,0.05],
                                'MC_prior_range':[3,3],
                                'Multinest_prior':['truncated_gaussian',0.2,0.05,3,3]},

                            'dTdP5':
                               {'initialization':None,
                                'MC_init_dis':['truncated_gaussian',0.12,0.045],
                                'MC_prior_range':[3,3],
                                'Multinest_prior':['truncated_gaussian',0.12,0.045,3,3]},

                            'dTdP6':
                               {'initialization':None,
                                'MC_init_dis':['truncated_gaussian',0.07,0.07],
                                'MC_prior_range':[3,3],
                                'Multinest_prior':['truncated_gaussian',0.07,0.07,3,3]},
                            }}
            else:
                dictionary={
                'ptype':ptype,
                'params':{'Tbottom':
                            {'initialization':None,
                                'MC_init_dis':['uniform',2000,10000],
                                'MC_prior_range':[2000,10000],
                                'Multinest_prior':['uniform',2000,10000]}
                }}
                for i in range(num_coarsePress):
                    dictionary['params']["dTdP%d" % (i+1)] = {
                        'initialization': None,
                        'MC_init_dis': None,
                        'MC_prior_range': None,
                        'Multinest_prior': None}

        elif ptype==7 :

            # 'inversion': False -> non-inversion prior, T1 < T2 < T3 < Tconnect
            #                       and T(P) increasing with P (MCMC and MultiNest).
            #              True  -> T1, T2, T3, Tint independent; inversions allowed.
            dictionary={
                'ptype':ptype,
                'inversion':False,
                'params':{'Tint':
                           {'initialization':None,
                            'MC_init_dis':['normal',1200,200],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':None},

                          'alpha':
                           {'initialization': None,
                            'MC_init_dis':['uniform',1,2],
                            'MC_prior_range':[1,2],
                            'Multinest_prior': ['uniform',1, 2]},

                          'lndelta':
                           {'initialization':None,
                            'MC_init_dis':['normal',0.5,0.5],
                            'MC_prior_range':[-5,5],
                            'Multinest_prior':None},

                          'T1':
                           {'initialization':None, 
                            'MC_init_dis':['normal',1200,200],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':None},

                          'T2':
                           {'initialization':None,
                            'MC_init_dis':['normal',1200,200],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':None},

                          'T3':
                           {'initialization':None, 
                            'MC_init_dis':['normal',1200,200],
                            'MC_prior_range':[0,5000],
                            'Multinest_prior':None}
                         }}

        elif ptype==9:
                dictionary={'ptype':ptype,
                'params':{}}


        return dictionary



    def cloud_dic_gen(self,do_clouds,cloud_type_name,particle_dis=None):
        dictionary = {}
        if do_clouds==0:
            return {}
        
        else:

            # Repeated grey/powerlaw/clear clouds carry a '_N' suffix from
            # cloud_type_name_gen. Keep it on the parameter names so each
            # cloud gets its own parameters. Mie names keep the suffix in
            # the species part, which already makes their parameter names unique.
            base_name = cloud_type_name
            suffix = ''
            if '--' not in cloud_type_name:
                match = re.fullmatch(r'(.+?)(_\d+)', cloud_type_name)
                if match:
                    base_name, suffix = match.group(1), match.group(2)

            if base_name=='grey cloud deck':

                dictionary["patch"]={
                    # 'cloudnum': 99,
                    # 'cloud_name': cloud_type_name,
                    'cloudtype':2,
                    'params':{'logp_gcd'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['normal',1,0.1],
                                'MC_prior_range':[-4,2.4],
                                'Multinest_prior':None},
                              'dp_gcd'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['customized',dp_customized_distribution],  #lambda x: np.abs(0.1 * np.random.randn(x))
                                'MC_prior_range':[0,7],
                                'Multinest_prior':['uniform',0,7]},
                              'omega_gcd'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['uniform',0,1],
                                'MC_prior_range':[0,1],
                                'Multinest_prior':['uniform',0,1]}
                             }}

            elif base_name=='grey cloud slab':

                dictionary["patch"]={
                    # 'cloudnum': 99,
                    # 'cloud_name': cloud_type_name,
                    'cloudtype':1,

                    'params':{'tau_gcs'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['normal',10,1],
                                'MC_prior_range':[0,100],
                                'Multinest_prior':['uniform',0,100]},
                              'logp_gcs'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['normal',-0.2,0.1],
                                'MC_prior_range':[-4,2.4],
                                'Multinest_prior':None},
                              'dp_gcs'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['customized',dp_customized_distribution],
                                'MC_prior_range': None,  #correlated with logp_gcs [0, (phi[logp_gcs_index] - np.log10(press[0]))]
                                'Multinest_prior':None},
                              'omega_gcs'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['uniform',0,1],
                                'MC_prior_range':[0,1],
                                'Multinest_prior':['uniform',0,1]}
                             }}

            elif base_name=='powerlaw cloud deck':

                dictionary["patch"]={
                    # 'cloudnum': 89,
                    # 'cloud_name': cloud_type_name,
                    'cloud_type_name': cloud_type_name,
                    'cloudtype':2,

                    'params':{'logp_pcd'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['normal',-0.2,0.1],
                                'MC_prior_range':[-4,2.4],
                                'Multinest_prior':None},
                              'dp_pcd'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['customized',dp_customized_distribution],
                                'MC_prior_range':[0,7],
                                'Multinest_prior':['uniform',0,7]},
                              'omega_pcd'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['uniform',0,1],
                                'MC_prior_range':[0,1],
                                'Multinest_prior':['uniform',0,1]},
                              'alpha_pcd'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['normal',0,1],
                                'MC_prior_range':[-10,10],
                                'Multinest_prior':['uniform',-10,10]}
                             }}

            elif 'Mie scattering cloud deck' in cloud_type_name:
                
                cloudspecies=cloud_type_name.split('--')[1].split('.mieff')[0]
                # cloudnum=50
                
                if particle_dis=="hansen":
                    dictionary["patch"]={
                        # 'cloudnum': cloudnum,
                        # 'cloud_name': cloud_type_name,
                        'cloudtype':2,
                        "particle_dis":"hansen",
                        'params':{'logp_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['normal',1,0.1],
                                     'MC_prior_range':[-4,2.4],
                                     'Multinest_prior':None},
                                   'dp_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['customized',dp_customized_distribution],
                                     'MC_prior_range':[0,7],
                                     'Multinest_prior':['uniform',0,7]},
                                    'hansen_a_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['normal',-1.4,0.1],
                                     'MC_prior_range':[-3,3],
                                     'Multinest_prior':['uniform',-3,3]},
                                    'hansen_b_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['customized',hansen_b_customized_distribution],
                                     'MC_prior_range':[0,1],
                                     'Multinest_prior':['uniform',0,1]}
                                        }}
                                
                if particle_dis=="log_normal":
                    dictionary["patch"]={
                        # 'cloudnum': cloudnum,
                        # 'cloud_name': cloud_type_name,
                        'cloudtype':2,
                        "particle_dis":"log_normal",
                        'params':{'logp_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['normal',1,0.1],
                                     'MC_prior_range':[-4,2.4],
                                     'Multinest_prior':None},
                                    'dp_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['customized',dp_customized_distribution],
                                     'MC_prior_range':[0,7],
                                     'Multinest_prior':['uniform',0,7]},
                                    'mu_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['normal',0,1],
                                     'MC_prior_range':[-3,3],
                                     'Multinest_prior':['uniform',-3,3]},
                                    'sigma_mcd_%s'%cloudspecies:
                                    {'initialization':None,
                                     'MC_init_dis':['normal',0,1],
                                     'MC_prior_range':[0,1],
                                     'Multinest_prior':['uniform',0,1]}
                                        }}

            elif base_name=='powerlaw cloud slab':

                dictionary["patch"]={
                    # 'cloudnum': 89,
                    # 'cloud_name': cloud_type_name,
                    'cloudtype':1,

                    'params':{'tau_pcs'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['normal',10,1],
                                'MC_prior_range':[0,100],
                                'Multinest_prior':['uniform',0,100]},
                              'logp_pcs'+suffix:
                               {'initialization':None,
                                'MC_init_dis':['normal',-0.2,0.5],
                                'MC_prior_range':[-4,2.4],
                                'Multinest_prior':None},
                              'dp_pcs'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['customized', dp_customized_distribution],
                                'MC_prior_range':None,  #correlated with logp_gcs [0, (phi[logp_gcs_index] - np.log10(press[0]))],
                                'Multinest_prior':None},
                              'omega_pcs'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['uniform',0,1],
                                'MC_prior_range':[0,1],
                                'Multinest_prior':['uniform',0,1]},
                              'alpha_pcs'+suffix:
                              {'initialization':None,
                                'MC_init_dis':['normal',0,1],
                                'MC_prior_range':[-10,10],
                                'Multinest_prior':['uniform',-10,10]}
                             }}


            elif 'Mie scattering cloud slab' in cloud_type_name:
                cloudspecies=cloud_type_name.split('--')[1].split('.mieff')[0]
                # cloudnum=50

                if particle_dis=="hansen":
                    dictionary["patch"]={
                        # 'cloudnum': cloudnum,
                        # 'cloud_name': cloud_type_name,
                        'cloudtype':1,
                        'particle_dis':"hansen",
                        'params':{'tau_mcs_%s'%cloudspecies:
                                   {'initialization':None,
                                    'MC_init_dis':['normal',10,1],
                                    'MC_prior_range':[0,100],
                                    'Multinest_prior':['uniform',0,100]
                                },
                                  'logp_mcs_%s'%cloudspecies:
                                   {'initialization':None,
                                    'MC_init_dis':['normal',-0.2,0.5],
                                    'MC_prior_range':[-4,2.4],
                                    'Multinest_prior':None},
                                  'dp_mcs_%s'%cloudspecies:
                                  {'initialization':None,
                                    'MC_init_dis':['customized',dp_customized_distribution],
                                    'MC_prior_range': None, #correlated with logp_gcs [0, (phi[logp_gcs_index] - np.log10(press[0]))],
                                    'Multinest_prior':None},
                                  'hansen_a_mcs_%s'%cloudspecies:
                                  {'initialization':None,
                                    'MC_init_dis':['normal',-1.4,0.1],
                                    'MC_prior_range':[-3,3],
                                    'Multinest_prior':['uniform',-3,3]},
                                  'hansen_b_mcs_%s'%cloudspecies:
                                  {'initialization':None,
                                    'MC_init_dis':['customized',hansen_b_customized_distribution], #lambda x: np.abs(0.2+0.05 * np.random.randn(x))
                                    'MC_prior_range':[0,1],
                                    'Multinest_prior':['uniform',0,1]}
                                     }}

                if particle_dis=="log_normal":
                    dictionary["patch"]={
                        # 'cloudnum': cloudnum,
                        # 'cloud_name': cloud_type_name,
                        'cloudtype':1,
                        'particle_dis':"log_normal",
                        'params':{'tau_mcs_%s'%cloudspecies:
                                   {'initialization':None,
                                    'MC_init_dis':['normal',10,1],
                                    'MC_prior_range':[0,100],
                                    'Multinest_prior':['uniform',0,100]},
                                  'logp_mcs_%s'%cloudspecies:
                                   {'initialization':None,
                                    'MC_init_dis':['normal',-0.2,0.5],
                                    'MC_prior_range':[-4,2.4],
                                    'Multinest_prior':None},
                                  'dp_mcs_%s'%cloudspecies:
                                  {'initialization':None,
                                    'MC_init_dis':['customized',dp_customized_distribution],
                                    'MC_prior_range':None,   #correlated with logp_gcs [0, (phi[logp_gcs_index] - np.log10(press[0]))]
                                    'Multinest_prior':None},
                                  'mu_mcs_%s'%cloudspecies:
                                  {'initialization':None,
                                    'MC_init_dis':['normal',0,1],
                                    'MC_prior_range':[-3,3],
                                    'Multinest_prior':['uniform',-3,3]},
                                  'sigma_mcs_%s'%cloudspecies:
                                  {'initialization':None,
                                    'MC_init_dis':['normal',0,1],
                                    'MC_prior_range':[0,1],
                                    'Multinest_prior':['uniform',0,1]}
                                     }}

            elif base_name=='clear':
                dictionary["patch"]={'params':{}}

            else:
                raise ValueError(f"Unrecognised cloud type name {cloud_type_name!r}.")

            return dictionary
    
    
    def refinement_params_dic_gen(self):
        """
        Initialize model configuration dictionary based on the specified method.
    
        """
        
        
        dictionary = {}


        if self.samplemode.lower() == 'mcmc':
            dictionary['params'] = {
                'logg': {
                    'initialization': None,
                    'MC_init_dis': ['normal', 4.5, 0.1],
                    'MC_prior_range':[0,6],
                    'Multinest_prior':None
                },
                'r2d2': {
                    'initialization': None,
                    'MC_init_dis': ['normal', 0, 1],
                    'MC_prior_range':[0,1],
                    'Multinest_prior':None
                }}
 
            if self.vrad==False:
                dictionary['params']['dlambda']={
                        'initialization': None,
                        'MC_init_dis':  ['normal', 0, 0.001],
                        'MC_prior_range':[-0.01,0.01],
                        'Multinest_prior':None
                    }
            elif self.vrad==True:
                dictionary['params']['vrad']={
                        'initialization': None,
                        'MC_init_dis':  ['normal', 0, 2],
                        'MC_prior_range':[-250,250],
                        'Multinest_prior':None
                    }
            if self.vsini==True:
                dictionary['params']['vsini']={
                        'initialization': None,
                        'MC_init_dis':   ['uniform', 0, 100],
                        'MC_prior_range':[0,100],
                        'Multinest_prior':None
                    }
                
            if getattr(self, "instrument", None) is not None and getattr(self.instrument, "scales", None) is not None:
                scales_parameter_max = int(np.max(self.instrument.scales))
                if scales_parameter_max > 0:
                    for i in range(1, scales_parameter_max + 1):
                        dictionary['params'][f'scale{i}'] = {
                        'initialization': None,
                        'MC_init_dis':   ['normal', 1, 0.001],
                        'MC_prior_range':[0.1,10],
                        'Multinest_prior':None
                        }
                
        elif self.samplemode.lower() in ('multinest', 'nautilus'):
            dictionary['params'] = {
                    'M': {
                        'initialization': None,
                        'MC_init_dis':    ['normal', 4.5, 0.1],
                        'MC_prior_range': [1.0,80],
                        'Multinest_prior':['uniform',1.0,80]
                    },
                    'R': {
                        'initialization': None,
                        'MC_init_dis':    ['normal', 0, 1],
                        'MC_prior_range': [0.5,2.5],
                        'Multinest_prior':['uniform',0.5,2.5]
                    }}
            
            if self.vrad==False:
                dictionary['params']['dlambda']={
                        'initialization': None,
                        'MC_init_dis':    ['normal', 0, 0.001],
                        'MC_prior_range': [-0.01,0.01],
                        'Multinest_prior': ['uniform',-0.01,0.01]
                    }
            elif self.vrad==True:
                dictionary['params']['vrad']={
                        'initialization': None,
                        'MC_init_dis':    ['normal', 0, 2],
                        'MC_prior_range': [-250,250],
                        'Multinest_prior': ['uniform',-250,250]
                    }
                
            if self.vsini==True:
                dictionary['params']['vsini']={
                        'initialization': None,
                        'MC_init_dis':    ['uniform', 0, 100],
                        'MC_prior_range': [0,100],
                        'Multinest_prior': ['uniform',0,100]
                    }
          
            if getattr(self, "instrument", None) is not None and getattr(self.instrument, "scales", None) is not None:
                    scales_parameter_max = int(np.max(self.instrument.scales))
                    if scales_parameter_max > 0:
                        for i in range(1, scales_parameter_max + 1):
                            dictionary['params'][f'scale{i}'] = {
                                'initialization': None,
                                'MC_init_dis':    ['normal', 1, 0.001],
                                'MC_prior_range': [0.5,2],
                                'Multinest_prior':['uniform',0.5,2]
                            }
        else:
            raise ValueError("Unsupported samplemode. Please choose 'mcmc', 'multinest' or 'nautilus'.")
            
        # Remove 'scale1' and 'scale2' if fwhm condition is not met

        if self.fwhm is None:
            ndata=int(np.max(self.instrument.logf_flag))
    
        if self.fwhm is not None:
            if self.do_fudge==1:
                ndata=1
            else:
                ndata=0

        # Add tolerance parameters after 'dlambda'
        if self.do_fudge==1:
            for i in range(ndata):
                dictionary['params']["tolerance_parameter_%d" % (i+1)] = {
                    'initialization': None,
                    'MC_init_dis':    ['customized', 0],
                    'MC_prior_range':  None, 
                    'Multinest_prior': None
                }
        return dictionary


    
    
    def gas_allparams_gen(self,chemeq,gaslist,gastype_list):
        gas_dic= {}
        if chemeq==1:
             gas_dic= {'params':
                       {'mh':
                           {'initialization':None,
                            'MC_init_dis':    ['normal',0,0.1],
                            'MC_prior_range':  [-1,2],
                            'Multinest_prior':  ['uniform',-1,2]},
                       'co':
                           {'initialization':None,
                            'MC_init_dis':    ['uniform',0.25,2.5],
                            'MC_prior_range':  [0.25,2.5],
                            'Multinest_prior': ['uniform',0.25,2.5]}
                      }}

        elif chemeq==0:
            gasnum=len(gaslist)
            gaslist_lower = [gas.lower() for gas in gaslist]

            if gaslist_lower[-2:] == ['k', 'na']:
                gasnum=gasnum-1
                gaslist=list(gaslist[0:-2])+["K_Na"]
                
            elif gaslist_lower[-3:] == ['k','na','cs']:
                gasnum=gasnum-2
                gaslist=list(gaslist[0:-3])+['K_Na_Cs']
                
                
            for i in range(0,gasnum):
                dic=self.gas_dic_gen(gaslist[i],gastype_list[i])
                gas_dic.update(dic)  

        return gas_dic
    

    def cloud_type_name_gen(self,do_clouds,cloud_name,cloud_type):
        cloud_type_name=[]

        #for i in range(len(cloud_name)):
        
        if do_clouds==0:  # No clouds at all
            return ['clear']  # or return empty list if code can handle it
        
        else:
            for i in range(len(cloud_name)):
                name = cloud_name[i]
                ctype = cloud_type[i]

                if isinstance(name, list):
                    name = name[0]
                if isinstance(ctype, list):
                    ctype = ctype[0]
            
                if name.lower() != 'clear' and ctype.lower() not in ('deck', 'slab'):
                    raise ValueError(
                        f"Invalid cloud geometry {ctype!r} for {name!r}. "
                        "Use 'deck' or 'slab'."
                    )

                if name.lower()=='clear':
                    cloud_type_name.append('clear')
                elif name.lower()=='powerlaw':

                    cloud_type_name.append('powerlaw cloud '+ctype.lower())

                elif name.lower()=='grey':
                    cloud_type_name.append('grey cloud '+ctype.lower())

                else:
                    cloud_type_name.append('Mie scattering cloud '+ctype.lower()+'--'+name)

        # ---- Deduplicate with suffixes (start from _1) ----
            counts = defaultdict(int)
            result = []

            for s in cloud_type_name:
                counts[s] += 1
                if counts[s] == 1:
                    result.append(s)
                else:
                    # insert suffix before .mieff if present
                    if '.mieff' in s:
                        base, ext = s.rsplit('.mieff', 1)
                        result.append(f"{base}_{counts[s]-1}.mieff{ext}")
                    else:
                        result.append(f"{s}_{counts[s]}")

            return result        
        # return cloud_type_name
        
  

    def cloud_allparams_gen(self,do_clouds,npatches,cloud_type_name,cloudpatch_index,particle_dis):
        cloud_dic = {}

        if do_clouds > 0:
            if npatches > 1:
                cloud_dic["fcld"] = {
                    'initialization': None,
                    'MC_init_dis':     ['uniform', 0, 1],
                    'MC_prior_range':  [0,1],
                    'Multinest_prior':  ['uniform',0,1]
                }

            for i in range(npatches):
                for j in range(len(cloudpatch_index)):
                    if i + 1 in cloudpatch_index[j]:
                        dic = self.cloud_dic_gen(do_clouds, cloud_type_name[j], particle_dis[j])
                        patch_key = f"patch {i + 1}"
                        if patch_key not in cloud_dic:
                            cloud_dic[patch_key] = {}
                        cloud_dic[patch_key][cloud_type_name[j]] = dic["patch"]

            return cloud_dic
        else:
            return {}


    def added_params(self,param):
        self.dictionary.setdefault("added_params", {})[f"{param}"] = {
                'initialization': None,
                'distribution': ['normal', 0, 1],
                'MC_init_dis': ['normal', 0, 1],
                'MC_prior_range': None,
                'Multinest_prior': None}

    def add_hminus_perturbation(self, fixed_co=1.0, fixed_met=None):
        """Enable metallicity-dependent H- BFF profile perturbations.

        H- is obtained from the chemical-equilibrium ion grid rather than
        treated as a directly retrieved gas abundance.
        fixed_met=None retrieves metallicity (the default); fixed_met=0.0
        fixes the BFF grid metallicity to solar, in dex relative to solar.
        """
        if self.chemeq != 0:
            raise ValueError(
                "H- perturbation requires free chemistry (chemeq=0)")

        if fixed_met is not None:
            fixed_met = float(fixed_met)
            if not np.isfinite(fixed_met):
                raise ValueError("fixed_met must be finite or None")

        self.dictionary["hminus"] = {
            "enabled": True,
            "fixed_co": float(fixed_co),
            "fixed_met": fixed_met,
            "params": {
                "logP_ref_hmins": {
                    'initialization': None,
                    'MC_init_dis': ['normal', -1.0, 0.2],
                    'MC_prior_range': [-4, 2.4],
                    'Multinest_prior': ['uniform', -4, 2.4]},
                "dp_hmins": {
                    'initialization': None,
                    'MC_init_dis': ['customized',dp_customized_distribution],
                    'MC_prior_range':[0,4],
                    'Multinest_prior':['uniform',0,4]},
                "abun_var_hmins": {
                    'initialization': None,
                    'MC_init_dis': ['normal', 1.0, 0.1],
                    'MC_prior_range': [-5, 5],
                    'Multinest_prior': ['uniform', -5, 5]},
                "met": {
                    'initialization': None,
                    'MC_init_dis': ['uniform', -1, 2],
                    'MC_prior_range': [-1, 2],
                    'Multinest_prior': ['uniform', -1, 2]}}}
        if fixed_met is not None:
            del self.dictionary["hminus"]["params"]["met"]

    
    
    def retrieval_para_dic_gen(self,chemeq,gaslist,gastype_list,fwhm,do_fudge,ptype,num_coarsePress,num_finePress,do_clouds,npatches,cloud_name,cloud_type,cloudpatch_index,particle_dis):
        retrieval_param={}
        gas_dic=self.gas_allparams_gen(chemeq,gaslist,gastype_list)
        refinement_dic=self.refinement_params_dic_gen()
        pt_dic=self.pt_dic_gen(ptype,num_coarsePress,num_finePress)
        cloud_type_name=self.cloud_type_name_gen(do_clouds,cloud_name,cloud_type)
        cloud_dic=self.cloud_allparams_gen(do_clouds,npatches,cloud_type_name,cloudpatch_index,particle_dis) 
        retrieval_param["gas"]=gas_dic
        retrieval_param["refinement_params"]=refinement_dic
        retrieval_param["pt"]=pt_dic
        retrieval_param["cloud"]=cloud_dic

        return retrieval_param
    
    
    def update_dictionary(self):
        """Update the model configuration dictionary with the current attributes."""
        self.dictionary.update(self.dictionary)

            
    def __str__(self):
        s = []
        
        # Retrieve cloud keys
        cloud_keys = self.dictionary.get('cloud', {}).keys()
        ncloud = len(cloud_keys) - 1 if len(cloud_keys) > 1 else 1

        # Loop through cloud patches and retrieve their parameter keys
        for i in range(ncloud):
            patch_key = f'patch {i + 1}'
            cloud_types = self.dictionary['cloud'].get(patch_key, {}).keys()
            patch_params = [param for cloud_type in cloud_types for param in self.dictionary['cloud'][patch_key][cloud_type]['params'].keys()]
            s.append(f'  -- {patch_key}: {patch_params}\n')
        s = ''.join(s)

        # Retrieve gas, refinement_params, and pt parameter keys
        gas_keys = self.dictionary.get('gas', {}).keys()
        refinement_keys = self.dictionary.get('refinement_params', {}).get('params', {}).keys()
        pt_keys = self.dictionary.get('pt', {}).get('params', {}).keys()

        add_params_keys  = self.dictionary.get("added_params", {}).keys()

        # Format and return the complete string
        return (
            'retrieval_param: \n------------\n'
            f'- gas : {list(gas_keys)}\n'
            f'- refinement_params : {list(refinement_keys)}\n'
            f'- pt : {list(pt_keys)}\n'
            f'- cloud : {list(cloud_keys)}\n'
            f'{s}'
            f'- added_params: {list(add_params_keys)}\n'
        )
    



def dp_customized_distribution(x):
    return np.abs(0.1 * np.random.randn(x))


def hansen_b_customized_distribution(x):
    return np.abs(0.2+0.05 * np.random.randn(x))

            

def gas_parameter_source(dic, gas, parameter):
    """Return the owner of a gas parameter; old configurations stay independent."""
    return dic.get('gas_parameter_sharing', {}).get(parameter, {}).get(gas, gas)


def gas_parameter_name(dic, gas, parameter):
    source = gas_parameter_source(dic, gas, parameter)
    return f"{parameter}_{source}"


def get_all_parametres(dic):

    """
    Flatten a nested retrieval parameter dictionary into an ordered list of 
    parameter names and initial values.

    This function extracts parameters from multiple sections:
      - Gas parameters (either free chemistry or chemical equilibrium)
      - Refinement parameters
      - Temperature profile (PT) parameters
    - Cloud parameters (including patchy clouds)
    - Cloud parameters (including patchy clouds)
      - Any user-added parameters

    Parameters
    ----------
    dic : dict
        Nested dictionary of retrieval parameters, typically structured as:
        dic['gas'], dic['refinement_params'], dic['pt'], dic['cloud'], dic['added_params'].
        Each parameter entry should have a 'params' dict with 'initialization'.

    Returns
    -------
    all_params : list of str
        Ordered list of parameter names, flattened across all sections.

    all_params_values : list
        Corresponding list of initial values for each parameter.

    """

    # -------------------------------
    # Gas parameters
    # -------------------------------
    gaslist = list(dic['gas'].keys())
    gastype_values = [info['gastype'] for key, info in dic['gas'].items() if 'gastype' in info]
    
    gas=[]
    gas_values=[]
    
    if gaslist[0]=='params':
        gas+=list(dic['gas']['params'].keys())
        gas_values+=[info['initialization'] for key, info in dic['gas']['params'].items() if 'initialization' in info]

    else:
        for i in range(len(gaslist)):
            gas.append(gaslist[i])
            gas_values.append(dic['gas'][gaslist[i]]['params']['log_abund']['initialization'])
            if gastype_values[i] in ('N', 'I'):
                gas.append(gas_parameter_name(dic, gaslist[i], "p_ref"))
                gas.append(gas_parameter_name(dic, gaslist[i], "alpha"))
                gas_values.append(dic['gas'][gas_parameter_source(dic, gaslist[i], 'p_ref')]['params']['p_ref']['initialization'])
                gas_values.append(dic['gas'][gas_parameter_source(dic, gaslist[i], 'alpha')]['params']['alpha']['initialization'])

    # -------------------------------
    # Refinement parameters
    # -------------------------------
    refinement_params = list(dic['refinement_params']['params'].keys())
    refinement_params_values = [dic['refinement_params']['params'][p]['initialization'] for p in refinement_params]

    # -------------------------------
    # Temperature profile (PT) parameters
    # -------------------------------
    pt = list(dic['pt']['params'].keys())
    pt_values = [dic['pt']['params'][p]['initialization'] for p in pt]
    
    
    # -------------------------------
    # Cloud parameters
    # -------------------------------
    cloud = []
    cloud_values = []
    if 'cloud' in dic:
        if 'fcld' in dic['cloud']:
            cloud.append('fcld')
            cloud_values.append(dic['cloud']['fcld']['initialization'])
        for patch_key in dic['cloud']:
            if patch_key.startswith('patch'):
                for cloud_key in dic['cloud'][patch_key]:
                    for param_key in dic['cloud'][patch_key][cloud_key]['params']:
                        cloud.append(f"{param_key}")
                        cloud_values.append(dic['cloud'][patch_key][cloud_key]['params'][param_key]['initialization'])

    all_params = gas + refinement_params + pt + cloud
    all_params_values = gas_values + refinement_params_values + pt_values + cloud_values

    # -------------------------------
    # Added / user-defined parameters
    # -------------------------------
    if 'added_params' in dic.keys():
        added_dic = list(dic['added_params'].keys())
        added_values = [dic['added_params'][p]['initialization'] for p in added_dic]

        all_params += added_dic
        all_params_values += added_values

    if dic.get('hminus', {}).get('enabled', False):
        hminus_params = dic['hminus']['params']
        all_params += list(hminus_params.keys())
        all_params_values += [
            info['initialization'] for info in hminus_params.values()]

    # -------------------------------
    # Remove duplicate parameters, preserving first occurrence
    # -------------------------------
    unique_params = {}
    for param, value in zip(all_params, all_params_values):
        if param not in unique_params:
            unique_params[param] = value
            
    return list(unique_params.keys()), list(unique_params.values())



def update_dictionary(dic, params_instance):
     
    """
    Update the retrieval dictionary with current parameter values.

    This function writes back values from a `params_instance` (typically a namedtuple
    of all parameters, e.g., from MCMC or MultiNest) into the nested `dic` structure.
    It handles:
      - Gas parameters (free or chemical equilibrium)
      - Refinement parameters
      - PT (temperature profile) parameters
      - Added user parameters
      - Cloud parameters (patchy or single fcld parameter)

    Parameters
    ----------
    dic : dict
        Nested dictionary of retrieval parameters (same format as used in
        `get_all_parametres`).

    params_instance : namedtuple
        Flattened parameter instance, with attribute names matching `all_params` from
        `get_all_parametres`.

    Returns
    -------
    dic : dict
        Same dictionary object, updated in-place with `params_instance` values.

    Warnings
    --------
    - If a parameter exists in `dic` but not in `params_instance`, a warning is raised.
    - Parameters in `params_instance` but not in `dic` are ignored.
    """

    # -------------------------------
    # Update gas parameters
    # -------------------------------
    gastype_values = [info['gastype'] for key, info in dic['gas'].items() if 'gastype' in info]
    gaslist=list(dic['gas'].keys())
    for i in range(len(gaslist)):
        dic['gas'][gaslist[i]]['params']['log_abund']['initialization'] = getattr(params_instance, gaslist[i])
        if gastype_values[i] in ('N', 'I'):
            dic['gas'][gaslist[i]]['params']['p_ref']['initialization'] = getattr(params_instance, gas_parameter_name(dic, gaslist[i], "p_ref"))
            dic['gas'][gaslist[i]]['params']['alpha']['initialization'] = getattr(params_instance, gas_parameter_name(dic, gaslist[i], "alpha"))

    # -------------------------------
    # Update refinement parameters
    # -------------------------------
    for param in dic['refinement_params']['params'].keys():
        dic['refinement_params']['params'][param]['initialization'] = getattr(params_instance, param)
    
    # -------------------------------
    # Update PT parameters
    # -------------------------------
    for param in dic['pt']['params'].keys():
        dic['pt']['params'][param]['initialization'] = getattr(params_instance, param)

    # -------------------------------
    # Update added parameters
    # -------------------------------
    if 'added_params' in dic.keys():
        for param in dic['added_params'].keys():
            dic['added_params'][param]['initialization'] = getattr(params_instance, param)

    if dic.get('hminus', {}).get('enabled', False):
        for param in dic['hminus']['params']:
            dic['hminus']['params'][param]['initialization'] = getattr(
                params_instance, param)
    
    # -------------------------------
    # Update cloud parameters
    # -------------------------------
    if 'cloud' in dic and dic['cloud']:
        if 'patch 1' in dic['cloud']:
            for cloud_type in dic['cloud']['patch 1'].keys():
                for param in dic['cloud']['patch 1'][cloud_type]['params'].keys():
                    if hasattr(params_instance, param):
                        dic['cloud']['patch 1'][cloud_type]['params'][param]['initialization'] = getattr(params_instance, param)

        if 'fcld' in dic['cloud'] and hasattr(params_instance, 'fcld'):
            dic['cloud']['fcld']['initialization'] = getattr(params_instance, 'fcld')

        if 'patch 2' in dic['cloud']:
            for cloud_type in dic['cloud']['patch 2'].keys():
                for param in dic['cloud']['patch 2'][cloud_type]['params'].keys():
                    if hasattr(params_instance, param):
                        dic['cloud']['patch 2'][cloud_type]['params'][param]['initialization'] = getattr(params_instance, param)
    
    return dic





# def get_distribution_values(dic):
#     """
#     Recursively extract all 'MC_init_dis' entries from a dictionary.

#     Parameters
#     ----------
#     dic : dict
#         Dictionary containing retrieval parameters. The dictionary may contain
#         arbitrary levels of nesting (dicts or lists), with some dicts including
#         a 'MC_init_dis key.

#     Returns
#     -------
#     distribution_values : list
#         List of all values associated with the 'MC_init_dis' keys found in `dic`.
#         Each value is usually a list like ['uniform', 0.0, 1.0] or ['normal', 0, 0.1].
#     """

#     distribution_values = []

#     def recurse(d):
#         if isinstance(d, dict):
#             for key, value in d.items():
#                 if key == 'MC_init_dis':
#                     distribution_values.append(value)
#                 else:
#                     recurse(value)
#         elif isinstance(d, list):
#             for item in d:
#                 recurse(item)

#     recurse(dic)
#     return distribution_values





def get_dis_range_priors(dic):
    """
    Extract:
      - MC_init_dis
      - MC_prior_range
      - Multinest_prior

    from a nested retrieval dictionary.

    Returns
    -------
    prior_ranges : dict
    mc_init_dis  : dict
    multinest_priors : dict
    """

    mc_ranges = {}
    mc_init_dis = {}
    multinest_priors = {}

    # ---------------------------------
    # Gas parameters
    # ---------------------------------
    gaslist = list(dic['gas'].keys())

    if gaslist[0] == 'params':

        for param, info in dic['gas']['params'].items():
            mc_ranges[param] = info.get('MC_prior_range')
            mc_init_dis[param] = info.get('MC_init_dis')
            multinest_priors[param] = info.get('Multinest_prior')

    else:

        for gas in gaslist:
            gas_info = dic['gas'][gas]
            params = gas_info['params']

            # abundance
            mc_ranges[gas] = params['log_abund'].get('MC_prior_range')
            mc_init_dis[gas] = params['log_abund'].get('MC_init_dis')
            multinest_priors[gas] = params['log_abund'].get('Multinest_prior')

            # p_ref
            if 'p_ref' in params and gas_parameter_source(dic, gas, 'p_ref') == gas:
                key = f"p_ref_{gas}"
                mc_ranges[key] = params['p_ref'].get('MC_prior_range')
                mc_init_dis[key] = params['p_ref'].get('MC_init_dis')
                multinest_priors[key] = params['p_ref'].get('Multinest_prior')

            # alpha
            if 'alpha' in params and gas_parameter_source(dic, gas, 'alpha') == gas:
                key = f"alpha_{gas}"
                mc_ranges[key] = params['alpha'].get('MC_prior_range')
                mc_init_dis[key] = params['alpha'].get('MC_init_dis')
                multinest_priors[key] = params['alpha'].get('Multinest_prior')

    # ---------------------------------
    # Refinement parameters
    # ---------------------------------
    for param, info in dic['refinement_params']['params'].items():
        mc_ranges[param] = info.get('MC_prior_range')
        mc_init_dis[param] = info.get('MC_init_dis')
        multinest_priors[param] = info.get('Multinest_prior')

    # ---------------------------------
    # PT parameters
    # ---------------------------------
    for param, info in dic['pt']['params'].items():
        mc_ranges[param] = info.get('MC_prior_range')
        mc_init_dis[param] = info.get('MC_init_dis')
        multinest_priors[param] = info.get('Multinest_prior')

    # ---------------------------------
    # Cloud parameters
    # ---------------------------------
    if 'cloud' in dic:

        if 'fcld' in dic['cloud']:
            info = dic['cloud']['fcld']
            mc_ranges['fcld'] = info.get('MC_prior_range')
            mc_init_dis['fcld'] = info.get('MC_init_dis')
            multinest_priors['fcld'] = info.get('Multinest_prior')

        for patch_key, patch in dic['cloud'].items():
            if not patch_key.startswith('patch'):
                continue

            for cloud_key, cloud in patch.items():
                for param, info in cloud['params'].items():
                    mc_ranges[param] = info.get('MC_prior_range')
                    mc_init_dis[param] = info.get('MC_init_dis')
                    multinest_priors[param] = info.get('Multinest_prior')

    # ---------------------------------
    # Added parameters
    # ---------------------------------
    if 'added_params' in dic:
        for param, info in dic['added_params'].items():
            mc_ranges[param] = info.get('MC_prior_range')
            mc_init_dis[param] = info.get('MC_init_dis')
            multinest_priors[param] = info.get('Multinest_prior')

    if dic.get('hminus', {}).get('enabled', False):
        for param, info in dic['hminus']['params'].items():
            mc_ranges[param] = info.get('MC_prior_range')
            mc_init_dis[param] = info.get('MC_init_dis')
            multinest_priors[param] = info.get('Multinest_prior')

    return mc_init_dis,mc_ranges,multinest_priors




def MC_P0_gen(updated_dic,model_config_instance,args_instance, max_prior_attempts=3000):

    """
    Draw MCMC starting positions and retain only prior-valid walkers.

    Each candidate walker is drawn from the configured MC_init_dis distributions.
    It must have finite parameter values, satisfy every specified
    MC_prior_range, and have a finite log prior from Priors.Priors. Truncated
    Gaussian ranges specify left/right sigma counts and include their endpoints;
    other ranges specify strict lower/upper limits. The full
    prior check also tests coupled constraints, such as PT structure, cloud
    placement, and mass/radius, which independent parameter draws may violate.
    Accepted walkers are retained; every parameter of a rejected walker is
    redrawn until it passes or the attempt limit is reached.

    Parameters
    ----------
    updated_dic : dict
        Nested retrieval parameter dictionary containing MC_init_dis and
        MC_prior_range entries, in the order used by get_dis_range_priors.
    
    model_config_instance : object
        Configuration object with attributes:
          - nwalkers : int, number of MCMC walkers
          - ndim : int, total number of parameters
    
    args_instance : object
        Model arguments required by Priors.Priors, including the pressure grids,
        profile type, instrument settings, distance, and mass/radius limits.

    max_prior_attempts : int, optional
        Maximum number of candidate draws for a walker that keeps failing,
        including its first draw (default: 2000). This is a computational
        safeguard against endless retries, not a physical or prior bound.

    Returns
    -------
    p0 : ndarray, shape (nwalkers, ndim)
        Initial positions for all walkers in the MCMC chain.
        Draws from the initialization distributions conditioned on passing the
        bounds and finite-prior checks. These are not unrestricted draws from
        MC_init_dis or samples weighted by the full prior density.

    Raises
    ------
    ValueError
        If the attempt limit is less than one, the number of initialization
        distributions differs from ndim, or a distribution kind is unsupported.
    RuntimeError
        If walkers remain rejected after max_prior_attempts. The message gives
        the number remaining and the last rejection reason. Check overlap
        between initialization distributions and the joint prior before
        increasing the limit.

    Notes
    -----
    - Supports 'normal', 'uniform', and 'customized' draws. The
      'truncated_gaussian' label uses a normal proposal here; truncation is
      enforced by the subsequent bounds and prior checks.
    - Reusing Priors.Priors checks the same coupled constraints used during
      MCMC, avoiding starting walkers at immediately rejected prior states.
      Only finiteness is tested: a larger finite prior does not make a
      candidate more likely to be accepted by this initializer.
    - This conditions the starting ensemble without changing the posterior
      evaluated by the sampler. It does not evaluate spectra or likelihoods,
      guarantee adequate ensemble spread, or establish convergence.
    - Draws use NumPy's global random state. Reproducibility also requires any
      customized distribution callable to use a controlled random state.
    """

    nwalkers=model_config_instance.nwalkers
    ndim=model_config_instance.ndim
    p0 = np.empty([nwalkers,ndim])
    
    # Get all distributions for parameters
    # all_distributions=get_distribution_values(updated_dic)

    mc_init_dis,mc_ranges,multinest_priors=get_dis_range_priors(updated_dic)
    all_distributions=list(mc_init_dis.values())

    # if len(all_distributions) != ndim:
    #     warnings.warn(f"Number of distributions ({len(all_distributions)}) "
    #                   f"does not match ndim ({ndim}).", RuntimeWarning)
    
    # Import locally because Priors imports utils as well.
    from Priors import Priors
    from types import SimpleNamespace

    if max_prior_attempts < 1:
        raise ValueError("max_prior_attempts must be positive")
    if len(all_distributions) != ndim:
        raise ValueError("Initialization distributions do not match ndim")
    re_params = SimpleNamespace(dictionary=updated_dic, samplemode="mcmc")
    pending = np.arange(nwalkers)
    last_failure = ""

    for attempt in range(1, max_prior_attempts + 1):
        # Redraw whole rejected vectors to preserve correlations imposed by
        # the joint prior; retain walkers that have already passed.
        for i, distribution in enumerate(all_distributions):
            kind = distribution[0]
            if kind in ("normal", "truncated_gaussian"):
                mu, sigma = distribution[1:]
                values = mu + sigma * np.random.randn(pending.size)
            elif kind == "uniform":
                values = np.random.uniform(*distribution[1:], size=pending.size)
            elif kind == "customized":
                values = np.asarray(distribution[1](pending.size)).reshape(pending.size)
            else:
                raise ValueError(f"Unsupported initialization distribution: {kind}")
            p0[pending, i] = values

        rejected = []
        for walker in pending:
            theta = p0[walker]
            invalid = []
            for (name, bounds), value in zip(mc_ranges.items(), theta):
                if not np.isfinite(value):
                    invalid.append(name)
                elif bounds is not None:
                    distribution = mc_init_dis[name]
                    if distribution[0] == "truncated_gaussian":
                        mu, sigma = distribution[1:]
                        nleft, nright = bounds
                        lower = mu - nleft * sigma
                        upper = mu + nright * sigma
                        if not lower <= value <= upper:
                            invalid.append(name)
                    elif not bounds[0] < value < bounds[1]:
                        invalid.append(name)
            if invalid:
                last_failure = f"Parameter bounds/non-finite values: {invalid}"
            else:
                prior = Priors(theta, re_params, args_instance)
                if np.isfinite(prior.priors):
                    continue
                last_failure = prior.post_check_info
            rejected.append(walker)
        pending = np.asarray(rejected, dtype=int)
        if pending.size == 0:
            return p0

    raise RuntimeError(
        f"Could not initialize {pending.size}/{nwalkers} walkers after "
        f"{max_prior_attempts} draws per rejected walker. "
        f"Check initialization distributions against the joint prior. "
        f"Last rejection: {last_failure}"
    )

    # -------------------------------
    # Special initialization for temperature profiles (proftype = 1)
    # -------------------------------
    # if args_instance.proftype==1:

    #     all_params,all_params_values =get_all_parametres(updated_dic) 
    #     params_master = namedtuple('params',all_params)
    #     params_instance = params_master(*all_params_values)
    #     T_1_index=params_instance._fields.index('T_1')
    #     T_13_index=params_instance._fields.index('T_13')
    #     BTprof = np.loadtxt("data/BTtemp800_45_13.dat")

    #     for i in range(0, 13):  # 13 layer points ====> Total: 13 + 13 (gases+) +no cloud = 26
    #         p0[:,T_1_index+i] = (BTprof[i] - 200.) + (150. * np.random.randn(nwalkers).reshape(nwalkers))

    #     for i in range(0, nwalkers):
    #         while True:
    #             Tcheck = TPmod.set_prof(args_instance.proftype,args_instance.coarsePress,args_instance.press,p0[i, T_1_index:T_13_index+1])
    #             if min(Tcheck) > 1.0:
    #                 break
    #             else:
    #                 for i in range(0,13):
    #                     p0[:,T_1_index+i] = BTprof[i] + (50. * np.random.randn(nwalkers).reshape(nwalkers))

    return p0

    
    
def cloud_para_gen(dic):
    """
    Generate cloud-related parameters from the retrieval dictionary.

    This function extracts:
      - Cloud names
      - Cloud optical property names
      - Mapping of clouds to patches
      - Cloud particle size type codes

    Parameters
    ----------
    dic : dict
        Nested dictionary containing cloud definitions under 'cloud'.
        Expected format:
            dic['cloud']['patch 1'][cloud_name]['particle_dis']

    Returns
    -------
    cloudname_set : list of str
        Unique cloud names across all patches (excluding 'clear').

    cloud_opaname : ndarray, shape (nclouds,)
        Cloud opacity file names (or derived names) for each cloud.

    cloudmap : ndarray, shape (npatches, nclouds)
        Binary map indicating presence (1) or absence (0) of each cloud in each patch.

    cloudsize : ndarray, shape (nclouds,)
        Particle size type for each cloud:
          - 0 : unknown / default
          - 1 : Hansen distribution
          - 2 : log-normal distribution

    Notes
    -----
    - If 'cloud' key is missing or empty, returns default arrays of zeros.
    - Supports multiple patches (patch 1, patch 2, etc.).
    - Excludes entries containing 'clear' in the cloud name.
    """
    # -------------------------------
    # Case of no clouds
    # -------------------------------
    if 'cloud' not in dic or not dic['cloud']:

        npatches = 1
        nclouds = 1

        return np.zeros([nclouds]), np.zeros([nclouds]),np.zeros((npatches, nclouds)),np.zeros([nclouds])
    
    else:
    # -------------------------------
    # Determine number of patches
    # -------------------------------
        patch_numbers = [
        int(k.split(' ')[1])
        for k in list(dic['cloud'].keys())
        if k.startswith('patch') and k.split(' ')[1].isdigit()
    ]
        npatches = max(patch_numbers)

        # -------------------------------
        # Identify unique clouds and their particle sizes
        # -------------------------------
        cloudname_set = [] #Used a set (cloudname_set) to automatically remove duplicates.
        cloudsize =[]
        for i in range(npatches):
            for key in dic['cloud'][f'patch {i+1}']:
                if 'clear' not in key and key not in cloudname_set:
                    cloudname_set.append(key) 
                    particle_dis=dic['cloud'][f'patch {i+1}'][key].get("particle_dis", 0)
                    if particle_dis=='log_normal':
                        cloudsize.append(2)
                    elif particle_dis=='hansen':
                        cloudsize.append(1)
                    else:
                        cloudsize.append(0)

        # -------------------------------
        # Determine cloud optical property names
        # -------------------------------
        nclouds = len(cloudname_set)
        cloud_opaname= np.zeros([nclouds], dtype=object, order='F')

        for i in range(nclouds):
            if 'Mie'in cloudname_set[i]:
                cloud_opaname[i] = cloudname_set[i].split('--')[1]
            else:
                cloud_opaname[i] = cloudname_set[i].split(' ')[0]

        # -------------------------------
        # Create cloud map for patches
        # -------------------------------
        cloudmap = np.zeros((npatches, nclouds), dtype=int,order='F')
        # Populate arrays
        for idx, cloud in enumerate(cloudname_set):
            for i in range(npatches):
                if cloud in list(dic['cloud'][f'patch {i+1}'].keys()):
                    cloudmap[i,idx]= 1

         
        return cloudname_set,cloud_opaname,cloudmap,np.array(cloudsize) 


# def get_opacities(gaslist,w1,w2,press,xpath='../Linelists',xlist='gaslistR10K.dat',malk=0):
#     """
#     Load and interpolate gas opacity data for the requested wavelength and pressure ranges.
#     Parameters
#     ----------
#     gaslist : list of str
#         Names of gases to load opacities for.

#     w1, w2 : float
#         Wavelength range in microns [w1, w2] over which to extract opacities.

#     press : ndarray
#         Pressure array (Pa or bar, consistent with pickle data) to interpolate the opacity data onto.

#     xpath : str, optional
#         Path to directory containing opacity files. Default is '../Linelists'.

#     xlist : str, optional
#         File listing available opacity files and gas names. Default is 'gaslistR10K.dat'.

#     malk : int, optional
#         Special substitutions for alkali lines:
#           - 0 : no change
#           - 1 : use Mike's K_/Na_ files
#           - 2 : use 2021 K_/Na_ files
          
#     Returns
#     -------
#     linelist : ndarray, shape (ngas, npress, ntemps, nwave)
#         Interpolated opacity values on the requested pressure grid and wavelength range.
#         Values are in log10(cm^2/molecule) or similar units. NaNs are replaced by -50.0.

#     Notes
#     -----
#     - The function reads pickled opacity files. Each file must contain a tuple:
#       (rawwavenum, inpress, inlinetemps, inlinelist)
#     - The linelist is interpolated in log10 space for both pressure and opacity.
#     - The function can optionally modify gas names for alkali line updates (malk).
#     """
    
#     # Now we'll get the opacity files into an array
#     ngas = len(gaslist)
#     totgas = 0
#     gasdata = []
#     # -------------------------------
#     # Read the gas list file
#     # -------------------------------
#     with open(xlist) as fa:
#         for line_aa in fa.readlines():
#             if len(line_aa) == 0:
#                 break
#             totgas = totgas +1 
#             line_aa = line_aa.strip()
#             gasdata.append(line_aa.split())

#     # -------------------------------
#     # Match requested gases to available entries
#     # -------------------------------
#     list1 = []
#     for i in range(0,ngas):
#         for j in range(0,totgas):
#             if (gasdata[j][1].lower() == gaslist[i].lower()):
#                 list1.append(gasdata[j])

#     if (malk == 1):
#         for i in range (0,ngas):
#             list1[i] = [w.replace('K_', 'K_Mike_') for w in list1[i]]
#             list1[i] = [w.replace('Na_', 'Na_Mike_') for w in list1[i]]

#     if (malk == 2):
#         for i in range (0,ngas):
#             list1[i] = [w.replace('K_', 'K_2021_') for w in list1[i]]
#             list1[i] = [w.replace('Na_', 'Na_2021_') for w in list1[i]]



#     lists = [xpath+i[3] for i in list1[0:ngas]]
#     gasmass = np.asfortranarray(np.array([i[2] for i in list1[0:ngas]],dtype='float32'))

#     # -------------------------------
#     # Load the first gas file for wavelength and temperature grid
#     # -------------------------------
#     # get the basic framework from water list
#     rawwavenum, inpress, inlinetemps, inlinelist = pickle.load(open(lists[0], "rb"))

#     wn1 = 10000. / w2
#     wn2 = 10000. / w1
#     inwavenum = np.asfortranarray(rawwavenum[np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1)))],dtype='float64')
#     ntemps = inlinetemps.size
#     npress= press.size
#     nwave = inwavenum.size
#     r1 = np.amin(np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))))
#     r2 = np.amax(np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))))

#     # -------------------------------
#     # Interpolate linelist for each gas
#     # -------------------------------
#     # Here we are interpolating the linelist onto our fine pressure scale.
#     # pickles have linelist as 4th entry....
#     linelist = (np.zeros([ngas,npress,ntemps,nwave],order='F')).astype('float32', order='F')
#     for gas in range (0,ngas):
#         inlinelist= pickle.load(open(lists[gas], "rb" ) )[3]
#         for i in range (0,ntemps):
#             for j in range (r1,r2+1):
#                # print(f"gas={gas}, i={i}, j={j}")
#                # print("inpress shape:", inpress.shape)
#                # print("inlinelist[:, i, j] shape:", inlinelist[:, i, j].shape)
#                 pfit = interp1d(np.log10(inpress),np.log10(inlinelist[:,i,j]))
#                 linelist[gas,:,i,(j-r1)] = np.asfortranarray(pfit(np.log10(press)))
#     linelist[np.isnan(linelist)] = -50.0
    
#     # convert gaslist into fortran array of ascii strings for fortran code 
#     gasnames = np.empty((len(gaslist), 10), dtype='c')
#     for i in range(0,len(gaslist)):
#         gasnames[i,0:len(gaslist[i])] = gaslist[i]

#     gasnames = np.asfortranarray(gasnames,dtype='c')

#     return linelist



def get_newformat_HDF5(hf, target_name, filename="<unknown>"):

    keys = list(hf.keys())

    if target_name in hf and isinstance(hf[target_name], h5py.Group):
        g = hf[target_name]
    else:
        t = target_name.lower()
        g = None
        for k in keys:
            if isinstance(hf[k], h5py.Group) and k.lower() == t:
                g = hf[k]
                break

        if g is None:
            groups = [k for k in keys if isinstance(hf[k], h5py.Group)]
            if len(groups) == 1:
                g = hf[groups[0]]
            else:
                raise KeyError(
                    f"[NEW-FORMAT REQUIRED]\n"
                    f"File: {filename}\n"
                    f"Expected group '{target_name}' (case-insensitive) or a single group.\n"
                    f"Top-level keys: {keys}"
                )

    required = ['nu', 'log(P)', 'T', 'log(sigma)']
    missing = [r for r in required if r not in g]
    if missing:
        raise KeyError(
            f"[NEW-FORMAT REQUIRED]\n"
            f"File: {filename}\n"
            f"Group: {g.name}\n"
            f"Missing datasets: {missing}\n"
            f"Found datasets: {list(g.keys())}"
        )

    return g



def get_opacities(gaslist,w1,w2,press,xpath='../Linelists',xlist='gaslistR10K.dat',malk=0):

    """
    Load and interpolate gas opacity data for the requested wavelength and pressure ranges.
    Parameters
    ----------
    gaslist : list of str
        Names of gases to load opacities for.

    w1, w2 : float
        Wavelength range in microns [w1, w2] over which to extract opacities.

    press : ndarray
        Pressure array (Pa or bar, consistent with pickle data) to interpolate the opacity data onto.

    xpath : str, optional
        Path to directory containing opacity files. Default is '../Linelists'.

    xlist : str, optional
        File listing available opacity files and gas names. Default is 'gaslistR10K.dat'.

    malk : int, optional
        Special substitutions for alkali lines:
          - 0 : no change  Allard (the default)
          - 1 : use Mike's K_/Na_ files  Burrows' alkali opacities 
          - 2 : use 2021 K_/Na_ files
          
    Returns
    -------
    linelist : ndarray, shape (ngas, npress, ntemps, nwave)
        Interpolated opacity values on the requested pressure grid and wavelength range.
        Values are in log10(cm^2/molecule). NaNs are replaced by -50.0.

    Notes
    -----
    - The function reads pickled opacity files. Each file must contain a tuple:
      (rawwavenum, inpress, inlinetemps, inlinelist)
    - The linelist is interpolated in log10 space for both pressure and opacity.
    - HDF5 input: the log(sigma) units are read from the file header (group attribute
      'log_sigma_units' and/or the 'Units' attribute of the 'log(sigma)' dataset).
      log10(sigma/m^2) is converted to log10(sigma/cm^2); log10(sigma/cm^2) is kept.
      A ValueError is raised if no unit information is found.
    - The function can optionally modify gas names for alkali line updates (malk).

    - The function now also support HDF5 pacity files.

    """
    
    
    ngas = len(gaslist)
    totgas = 0
    gasdata = []
    # -------------------------------
    # Read the gas list file
    # -------------------------------
    with open(xlist) as fa:
        for line_aa in fa.readlines():
            if len(line_aa) == 0:
                break
            totgas = totgas +1 
            line_aa = line_aa.strip()
            gasdata.append(line_aa.split())

    list1 = []
    for i in range(0,ngas):
        for j in range(0,totgas):
            if (gasdata[j][1].lower() == gaslist[i].lower()):
                list1.append(gasdata[j])

    if gasdata[0][3].endswith(".pic"):


        if (malk == 1):
            for i in range (0,ngas):
                list1[i] = [w.replace('K_', 'K_Mike_') for w in list1[i]]
                list1[i] = [w.replace('Na_', 'Na_Mike_') for w in list1[i]]

        if (malk == 2):
            for i in range (0,ngas):
                list1[i] = [w.replace('K_', 'K_2021_') for w in list1[i]]
                list1[i] = [w.replace('Na_', 'Na_2021_') for w in list1[i]]
                

        if len(list1) < ngas:
            found = [x[1] for x in list1]
            missing = [g for g in gaslist if g.lower() not in [f.lower() for f in found]]
            raise ValueError(f"Could not find these gases in xlist: {missing}")


        lists = [xpath+i[3] for i in list1[0:ngas]]
        gasmass = np.asfortranarray(np.array([i[2] for i in list1[0:ngas]],dtype='float32'))

        # -------------------------------
        # Load the first gas file for wavelength and temperature grid
        # -------------------------------
        # get the basic framework from water list
        rawwavenum, inpress, inlinetemps, inlinelist = pickle.load(open(lists[0], "rb"))

        wn1 = 10000. / w2
        wn2 = 10000. / w1
        inwavenum = np.asfortranarray(rawwavenum[np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1)))],dtype='float64')
        ntemps = inlinetemps.size
        npress= press.size
        nwave = inwavenum.size
        r1 = np.amin(np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))))
        r2 = np.amax(np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))))

        # -------------------------------
        # Interpolate linelist for each gas
        # -------------------------------
        # Here we are interpolating the linelist onto our fine pressure scale.
        # pickles have linelist as 4th entry....
        
        linelist = (np.zeros([ngas,npress,ntemps,nwave],order='F')).astype('float32', order='F')
        for gas in range (0,ngas):
            inlinelist= pickle.load(open(lists[gas], "rb" ) )[3]
            for i in range (0,ntemps):
                for j in range (r1,r2+1):
                    pfit = interp1d(np.log10(inpress),np.log10(inlinelist[:,i,j]))
                    linelist[gas,:,i,(j-r1)] = np.asfortranarray(pfit(np.log10(press)))
        # Zero cross sections (e.g. truncated line wings in 12co_xsecs_R30K.pic)
        # give log10 = -inf; floor them like NaNs.
        linelist[np.isnan(linelist) | np.isneginf(linelist)] = -50.0


    elif gasdata[0][3].endswith(".hdf5"):

        if len(list1) < ngas:
            found = [x[1] for x in list1]
            print(found)
            missing = [g for g in gaslist if g.lower() not in [f.lower() for f in found]]
            raise ValueError(f"Could not find these gases in xlist: {missing}")

        lists = [xpath + i[3] for i in list1[0:ngas]]
    #     gasnum = np.asfortranarray(np.array([i[0] for i in list1[0:ngas]], dtype='i'))

        wn1 = 10000.0 / w2
        wn2 = 10000.0 / w1
        logP_target = np.log10(press)

        # Define slice indices and common grids from first gas
        with h5py.File(lists[0], 'r') as hf0:
            g0 = get_newformat_HDF5(hf0, gaslist[0])

            rawwavenum = np.array(g0['nu'], dtype='float64')
            inlinetemps = np.array(g0['T'], dtype='float32')
            in_logP_ref = np.array(g0['log(P)'], dtype='float64')

        mask = np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))
        idx = np.where(mask)[0]
        if idx.size == 0:
            raise ValueError("No wavenumbers found in the requested wavelength range.")
        r1 = int(idx.min())
        r2 = int(idx.max())

        ntemps = inlinetemps.size
        npress = press.size
        nwave = idx.size

        # marv expects a single-precision, Fortran-contiguous opacity array.
        linelist = np.zeros((ngas, npress, ntemps, nwave), order='F', dtype='float32')

        for gas in range(ngas):
            with h5py.File(lists[gas], 'r') as hf:
                g = get_newformat_HDF5(hf, gaslist[gas], filename=lists[gas])

                nu_gas = np.array(g['nu'], dtype='float64')
                T_gas = np.array(g['T'], dtype='float32')
                logP_gas = np.array(g['log(P)'], dtype='float64')
                log_sigma = np.array(g['log(sigma)'], dtype='float64')  # (nP, nT, nNu)

                # Fail fast on mismatched grids (prevents subtle, wrong results)
                if nu_gas.shape != rawwavenum.shape or not np.allclose(nu_gas, rawwavenum, rtol=0, atol=0):
                    raise ValueError(f"{gaslist[gas]}: 'nu' grid does not match the reference file exactly.")
                if T_gas.shape != inlinetemps.shape or not np.allclose(T_gas, inlinetemps, rtol=0, atol=0):
                    raise ValueError(f"{gaslist[gas]}: 'T' grid does not match the reference file exactly.")
                if log_sigma.shape != (logP_gas.size, T_gas.size, nu_gas.size):
                    raise ValueError(
                        f"{gaslist[gas]}: log(sigma) has unexpected shape {log_sigma.shape}; "
                        f"expected ({logP_gas.size}, {T_gas.size}, {nu_gas.size})."
                    )

                # Read the cross-section units from the file header.
                # Unit info can be on the group ('log_sigma_units') and/or on
                # the 'log(sigma)' dataset ('Units'). marv needs log10(sigma/cm^2).
                found_units = []
                if 'log_sigma_units' in g.attrs:
                    found_units.append(g.attrs['log_sigma_units'])
                if 'Units' in g['log(sigma)'].attrs:
                    found_units.append(g['log(sigma)'].attrs['Units'])

                unit_shift = []
                for u in found_units:
                    if isinstance(u, bytes):
                        u = u.decode()
                    u_clean = str(u).replace(' ', '').lower()
                    if u_clean == 'log10(sigma/cm^2)':
                        unit_shift.append(0.0)
                    elif u_clean == 'log10(sigma/m^2)':
                        unit_shift.append(4.0)   # m^2 -> cm^2
                    else:
                        raise ValueError(
                            f"{gaslist[gas]} ({lists[gas]}): unrecognised log(sigma) units '{u}'. "
                            f"Expected 'log10(sigma/cm^2)' or 'log10(sigma/m^2)'."
                        )

                if len(unit_shift) == 0:
                    raise ValueError(
                        f"{gaslist[gas]} ({lists[gas]}): no log(sigma) unit information found. "
                        f"Add a 'log_sigma_units' attribute to group '{g.name}' or a 'Units' "
                        f"attribute to its 'log(sigma)' dataset ('log10(sigma/cm^2)' or 'log10(sigma/m^2)')."
                    )
                if len(set(unit_shift)) > 1:
                    raise ValueError(
                        f"{gaslist[gas]} ({lists[gas]}): conflicting log(sigma) units in header: {found_units}."
                    )
                unit_shift = unit_shift[0]

                # Interpolate in log-pressure space
                for i in range(ntemps):
                    for j in range(r1, r2 + 1):
                        # Convert to log10(cm^2/molecule) for line_mixer.
                        y = log_sigma[:, i, j] + unit_shift
                        pfit = interp1d(
                            logP_gas, y,
                            kind='linear',
                            bounds_error=False,
                            fill_value='extrapolate'
                        )
                        linelist[gas, :, i, (j - r1)] = np.asfortranarray(pfit(logP_target))

        linelist[np.isnan(linelist)] = -50.0
        
    return linelist



        
    
    
    
def get_k_opacities(gaslist,w1,w2,press,xpath='../K_tables',xlist='gaslist_ck.dat'):
    #import exo_k as xk
    #from scipy.interpolate import interp1d
    # Now we'll get the opacity files into an array
    ngas = len(gaslist)
    totgas = 0
    gasdata = []
    with open(xlist) as fa:
        for line_aa in fa.readlines():
            if len(line_aa) == 0:
                break
            totgas = totgas +1 
            line_aa = line_aa.strip()
            gasdata.append(line_aa.split())


    list1 = []
    for i in range(0,ngas):
        for j in range(0,totgas):
            if (gasdata[j][1].lower() == gaslist[i].lower()):
                list1.append(gasdata[j])

    lists = [xpath+i[3] for i in list1[0:ngas]]
    gasmass = np.asfortranarray(np.array([i[2] for i in list1[0:ngas]],dtype='float32'))


    # c-k part
    
    with h5py.File(lists[0], "r") as f:
        inlinetemps = f['t'][:]             # temp grid
        inpress = f['p'][:]                 # press grid
        wn_all = f['bin_centers'][:]        # central points of wnumber bins in cm^-1
        ngauss = f['kcoeff'].shape[-1]      # number of g-points
        gpoints = f['samples'][:]           # abscissa of the g grid 
        weights = f['weights'][:]           #quadrature weights corresponding to the g points
    
    #kt0 = xk.Ktable(filename=lists[0])
    #inlinetemps = kt0.tgrid #temp grid, in the h5py the key is t
    #inpress = kt0.pgrid  #press grid, in the h5py the key is p
    #wn_all = kt0.wns #central points of wnumber bins in cm^-1, in the h5py the key is  bin_centers
    #ngauss = kt0.Ng  #number of g points, in the h5py we can retrieve is as ['kcoeff'].shape[-1]
    #gpoints = kt0.ggrid  #abscissa of the g grid , in the h5py the key is  samples             
    #weights = kt0.weights #quadrature weights corresponding to the g points, in the h5py the key is  weights
    

    #convert micron to cm^-1
    wn1 = 10000. / w2
    wn2 = 10000. / w1
    mask = (wn_all >= wn1) & (wn_all <= wn2)
    #inwavenum = np.asfortranarray(rawwavenum[np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1)))],dtype='float64')
    inwavenum = np.asfortranarray(wn_all[mask],dtype='float64')
    
    ntemps = inlinetemps.size
    npress= press.size
    nwave = inwavenum.size
    #r1 = np.amin(np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))))
    #r2 = np.amax(np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))))

    # Here we are interpolating the linelist onto our fine pressure scale.
    linelist = (np.zeros([ngas,ngauss,npress,ntemps,nwave],order='F')).astype('float32', order='F')

    for g, fname in enumerate(lists):     #loop over gases (e.g. 0=h2o, 1=ch4)
        #kt = xk.Ktable(filename=fname)    
        with h5py.File(fname, "r") as f:
            kcoeff = f['kcoeff'][:]
            pgrid = f['p'][:]
            
            for i in range(ntemps):           # loop over T
                for j, w in enumerate(np.where(mask)[0]):  # loop over selected wavelengths, 
                                                       # j is the index of the selected wavenumber bin within the masked range 
                                                       # w the actual index in the full wavenumber grid (kt.wns)
                    for gg in range(ngauss):  # loop over g-points (g-point indexing)
                
                        kslice = kcoeff[:, i, w, gg]   #[npress, ntemp, nwave, ngauss], opacity cross-section at all pressures, at temperature i, at wavenumber bin w, and at g-point gg
            
                        # interpolate onto retrieval pressure grid
                        pfit = interp1d(np.log10(pgrid), np.log10(kslice),
                                        bounds_error=False, fill_value=-50.0)
                        linelist[g, gg, :, i, j] = np.asfortranarray(pfit(np.log10(press))) #[gas, gg point, P, T, masked wave]
    
    # gas names for the Fortran code (blank padded; see fortran_gasnames)
    gasnames = fortran_gasnames(gaslist)
    gpoints = np.asfortranarray(gpoints, dtype='float32')
    weights = np.asfortranarray(weights, dtype='float32')
    
    return inlinetemps,inwavenum,linelist,gasnames,gasmass,nwave,gpoints,weights #these 2 needs to be float 32
    #also use pickle instead of h5




# Species the forward model takes from the chemical equilibrium table when
# do_bff = 1: e-, H and H- (bound-free/free-free opacity) and H2 and He (the
# bulk gas). Together they fill what the retrieved gases leave (main_mod).
BFF_SPECIES = ('e-', 'H', 'H-', 'H2', 'He')


def bff_species_indices(gasnames):
    """Indices of BFF_SPECIES in a chemical equilibrium table's gas names."""
    names = [str(g) for g in gasnames]
    missing = [sp for sp in BFF_SPECIES if sp not in names]
    if missing:
        raise ValueError(f"chemical equilibrium table has no {missing} "
                         f"(gases: {names[:12]}...)")
    return [names.index(sp) for sp in BFF_SPECIES]


def sort_bff_and_CE(chemeq,ce_table,press,gaslist):
    """
    Sort and interpolate chemical equilibrium (CE) and bound-free (BFF) opacity tables.

    Parameters
    ----------
    chemeq : int
        Flag for chemical equilibrium treatment:
        - 0: Only ion fractions (fixed metallicity)
        - 1: Full chemical equilibrium with requested gases

    ce_table : str
        Path to pickled chemical equilibrium table file. The pickle must contain:
        (metscale, coscale, Tgrid, Pgrid, gasnames, abunds)

    press : ndarray
        Pressure grid for the current model (Pa or bar, consistent with pickle data).

    gaslist : list of str
        List of gas names to extract from the CE table.

    Returns
    -------
    bff_raw : ndarray, shape (nT, n_layers, 5)
        log10 fractions of e-, H, H-, H2 and He (in that order) at solar
        metallicity and C/O = 1, interpolated onto the model pressure grid.
        With do_bff = 1 the forward model uses all five, scaled together to
        fill what the retrieved (trace) gases leave (BFF_SPECIES).

    Tgrid : ndarray
        Temperature grid from the CE table.

    metscale : ndarray
        Metallicity scale from the CE table.

    coscale : ndarray
        C/O ratio scale from the CE table.

    gases_myP : ndarray, shape (nmet, nco, nT, n_layers, 5+ngas)
        log10 abundances over the model pressure grid (chemeq = 1): e-, H,
        H-, H2 and He (BFF_SPECIES) first, then the requested gases. (Runargs
        pickled before this change have 3 leading columns: e-, H, H-.)

    Notes
    -----
    - For chemeq=0, only a subset of ion fractions is used (BFF raw).
    - For chemeq=1, all requested gases are interpolated, including optional 'h_mins'.
    - The function exits if any requested gas is missing from the CE table.
    """


    # Sort out the BFF opacity stuff and chemical equilibrium tables:
    metscale,coscale,Tgrid,Pgrid,gasnames,abunds = pickle.load( open(ce_table, "rb" ) )
    nabpress = Pgrid.size
    nabtemp = Tgrid.size
    nabgas = abunds.shape[4]
    nmet = metscale.size
    nco = coscale.size
    nlayers = press.size
    ngas = len(gaslist)


    nlead = len(BFF_SPECIES)
    bff_raw = np.zeros([nabtemp,nlayers,nlead])
    gases_myP = np.zeros([nmet,nco,nabtemp,nlayers,ngas+nlead])
    gases = np.zeros([nmet,nco,nabtemp,nabpress,ngas+nlead])

    if (chemeq == 0):
        # Just want the ion fractions for solar metallicity in this case
        ab_myP = np.empty([nabtemp,nlayers,nabgas])
        i1 = np.where(metscale == 0.0)
        i2 = np.where(coscale == 1.0)
        for gas in range (0,nabgas):
            for i in range (0,nabtemp):
                pfit = InterpolatedUnivariateSpline(Pgrid,np.log10(abunds[i1[0],i2[0],i,:,gas]),k=1)
                ab_myP[i,:,gas] = pfit(np.log10(press))

        for k, gas in enumerate(bff_species_indices(gasnames)):
            bff_raw[:,:,k] = ab_myP[:,:,gas]

    else:

        # In this case we need the rows for the gases we're doing, after
        # e-, H, H-, H2 and He (BFF_SPECIES)
        for k, gas in enumerate(bff_species_indices(gasnames)):
            gases[:,:,:,:,k] = abunds[:,:,:,:,gas]
        nmatch = 0

        if (gaslist[len(gaslist)-1] == 'h_mins'):

            for i in range(0,ngas-1):
                for j in range(0,nabgas):
                    if (gasnames[j].lower() == gaslist[i].lower()):
                        gases[:,:,:,:,i+nlead] = abunds[:,:,:,:,j]
                        nmatch = nmatch + 1
            # print(nmatch)
            if (nmatch != ngas-1):
                print("you've requested a gas that isn't in the Vischer table. Please check and try again.")
                sys.exit()
            
            gases[:,:,:,:,-1] = abunds[:,:,:,:,0]*0+1e-90

            for i in range(0,nmet):
                for j in range(0,nco):
                    for k in range(0,ngas+nlead):
                        for l in range(0,nabtemp):
                            pfit = InterpolatedUnivariateSpline(Pgrid,np.log10(gases[i,j,l,:,k]),k=1)
                            gases_myP[i,j,l,:,k] = pfit(np.log10(press))

        else:
            # In this case we need the rows for the gases we're doing and ion fractions
            # gases[:,:,:,:,0] = abunds[:,:,:,:,0] # 'e-'
            # gases[:,:,:,:,1] = abunds[:,:,:,:,2] # 'H'
            # gases[:,:,:,:,2] = abunds[:,:,:,:,4] # 'H-'
            # nmatch = 0


            for i in range(0,ngas):
                for j in range(0,nabgas):
                    if (gasnames[j].lower() == gaslist[i].lower()):
                        gases[:,:,:,:,i+nlead] = abunds[:,:,:,:,j]
                        nmatch = nmatch + 1
            if (nmatch != ngas):
                print("you've requested a gas that isn't in the Vischer table. Please check and try again.")
                sys.exit()

            for i in range(0,nmet):
                for j in range(0,nco):
                    for k in range(0,ngas+nlead):
                        for l in range(0,nabtemp):
                            pfit = InterpolatedUnivariateSpline(Pgrid,np.log10(gases[i,j,l,:,k]),k=1)
                            gases_myP[i,j,l,:,k] = pfit(np.log10(press))


    return bff_raw,Tgrid,metscale,coscale,gases_myP


def sort_bff_and_CE_met(chemeq, ce_table, press, gaslist):
    """Load BFF ion grids while retaining metallicity and C/O as axes.

    This is the metallicity-aware counterpart to :func:`sort_bff_and_CE`.
    For free chemistry, the returned BFF array has shape
    ``(nmet, nco, nT, nP_grid, 5)`` for e-, H, H-, H2 and He. Pressure interpolation
    is intentionally deferred until model evaluation, after interpolation at
    the retrieved metallicity and fixed C/O.
    """
    if chemeq != 0:
        bff_raw, Tgrid, metscale, coscale, gases_myP = sort_bff_and_CE(
            chemeq, ce_table, press, gaslist)
        return bff_raw, Tgrid, None, metscale, coscale, gases_myP

    metscale, coscale, Tgrid, Pgrid, gasnames, abunds = pickle.load(
        open(ce_table, "rb"))
    nmet = metscale.size
    nco = coscale.size
    nabtemp = Tgrid.size
    ngas = len(gaslist)

    bff_raw = np.empty((nmet, nco, nabtemp, Pgrid.size, len(BFF_SPECIES)))
    # e-, H, H-, H2, He
    for output_index, gas_index in enumerate(bff_species_indices(gasnames)):
        bff_raw[..., output_index] = abunds[..., gas_index]

    gases_myP = np.zeros(
        (nmet, nco, nabtemp, press.size, ngas + len(BFF_SPECIES)))
    return bff_raw, Tgrid, Pgrid, metscale, coscale, gases_myP



def get_clouddata(cloudname,cloudpath = "../Clouds/"):
    """
    Load cloud optical properties from a pickled cloud file and convert to Fortran-contiguous arrays.

    Parameters
    ----------
    cloudname : str
        Name of the cloud file (without extension) to load.
    cloudpath : str, optional
        Directory path where cloud files are stored. Default is "../Clouds/".

    Returns
    -------
    cloud : list of np.ndarray
        List containing 3 arrays in Fortran order (float64):
        - qscat_f : scattering efficiency
        - qext_f : extinction efficiency
        - cos_qscat_f : cosine of scattering angle

    miewave_f : np.ndarray
        Wavelength grid of the cloud particles, Fortran-contiguous, dtype=float64.

    mierad_f : np.ndarray
        Particle radii grid, Fortran-contiguous, dtype=float64.

    Notes
    -----
    - Pickled cloud files are expected to contain 5 arrays in order:
      (miewave, mierad, qscat, qext, cos_qscat)
    - Arrays are converted to Fortran order (column-major) to be compatible with Fortran routines.
    - Only qscat, qext, and cos_qscat are returned in the `cloud` list as required by the forward model.
    """


    with open(cloudpath + f'{cloudname}.pic', 'rb') as f:
        miewave, mierad, qscat, qext, cos_qscat = pickle.load(f)

    # Convert to Fortran order and float64

    miewave_f = np.asfortranarray(miewave, dtype=np.float64)
    mierad_f = np.asfortranarray(mierad, dtype=np.float64)
    qext_f = np.asfortranarray(qext, dtype=np.float64)
    qscat_f = np.asfortranarray(qscat, dtype=np.float64)
    cos_qscat_f = np.asfortranarray(cos_qscat, dtype=np.float64)

    # Flatten all arrays (column-major order for Fortran)
    # cloud = np.concatenate([
    #     miewave_f.ravel(order='F'),          # size: nwave
    #     mierad_f.ravel(order='F'),           # size: nrad
    #     qext_f.ravel(order='F'),             # size: nwave * nrad
    #     qscat_f.ravel(order='F'),
    #     cos_qscat_f.ravel(order='F')
    # ])

        # Flatten all arrays (column-major order for Fortran)
    cloud =[qscat_f,qext_f,cos_qscat_f]

    return cloud,miewave_f,mierad_f


    
def shared_memory_array(rank, comm, shape,datatype='d'):
    ''' 
    Creates a numpy array shared in memory across multiple cores.
    Taken from Ryan MacDonald's Poseidon. Adapted for multiple nodes by 
    Ben Burningham using github: rcthomas/example-allocate-shared.py

    Adapted from :
    https://stackoverflow.com/questions/32485122/shared-memory-in-mpi4py
    
    '''

    """
    datatype:
        'd' -> float64
        'f' -> float32
    """

    from mpi4py import MPI

    if datatype == 'd':
        mpi_type = MPI.DOUBLE
        np_type  = np.float64
    elif datatype == 'f':
        mpi_type = MPI.FLOAT
        np_type  = np.float32
    else:
        raise ValueError("datatype must be 'd' (float64) or 'f' (float32)")
    
    # Create a shared array of size given by product of each dimension.
    # Size the window by the requested type (4 bytes for float32), not
    # always 8: using MPI.DOUBLE here allocated twice the memory needed
    # for float32 arrays such as the line list and CIA tables.
    size = np.prod(shape)
    itemsize = mpi_type.Get_size()

    if (rank == 0): 
        nbytes = size * itemsize   # Array memory allocated for first process
    else:  
        nbytes = 0   # No memory storage on other processes
        
    # On rank 0, create the shared block
    # On other ranks, get a handle to it (known as a window in MPI speak)

    
    new_comm = MPI.Comm.Split(comm)
    win = MPI.Win.Allocate_shared(nbytes, itemsize, comm=new_comm) 
 
    # Create a numpy array whose data points to the shared memory
    buf, itemsize = win.Shared_query(0) 
    assert itemsize == mpi_type.Get_size() == np.dtype(np_type).itemsize
    array =  np.ndarray(buffer=buf, dtype=np_type, shape=shape,order='F')

    return array, win


# def get_gasdetails(gaslist,w1,w2,xpath='../Linelists',xlist='gaslistR10K.dat'):
#     """
#     Load gas opacity file details and prepare arrays for Fortran routines.

#     Parameters
#     ----------
#     gaslist : list of str
#         List of gas names to load (e.g., ['H2O', 'CO']).
#     w1 : float
#         Minimum wavelength (microns) of interest.
#     w2 : float
#         Maximum wavelength (microns) of interest.
#     xpath : str, optional
#         Path to directory containing gas opacity files. Default is '../Linelists'.
#     xlist : str, optional
#         ASCII file listing gas opacity files and metadata. Default is 'gaslistR10K.dat'.

#     Returns
#     -------
#     inlinetemps : np.ndarray
#         Array of temperatures in the opacity files (K).
#     inwavenum : np.ndarray
#         Wavenumber grid corresponding to the wavelength range [w1, w2], Fortran-contiguous.
#     gasnames : np.ndarray
#         Gas names as fixed-length ASCII array, Fortran-contiguous, dtype='c'.
#     gasmass : np.ndarray
#         Gas molecular weights, Fortran-contiguous, dtype=float32.
#     nwave : int
#         Number of wavelength points in the selected range.

#     Notes
#     -----
#     - The function reads the first gas opacity file to get the base wavenumber and temperature grids.
#     - Converts wavelength range [w1, w2] into wavenumber range [wn1, wn2].
#     - Outputs arrays are prepared for use with Fortran routines in the forward model.
#     """

#     ngas = len(gaslist)
#     totgas = 0
#     gasdata = []
#     with open(xlist) as fa:
#         for line_aa in fa.readlines():
#             if len(line_aa) == 0:
#                 break
#             totgas = totgas +1 
#             line_aa = line_aa.strip()
#             gasdata.append(line_aa.split())

#     list1 = []
#     for i in range(0,ngas):
#         for j in range(0,totgas):
#             if (gasdata[j][1].lower() == gaslist[i].lower()):
#                 list1.append(gasdata[j])


#     lists = [xpath+i[3] for i in list1[0:ngas]]
#     gasmass = np.asfortranarray(np.array([i[2] for i in list1[0:ngas]],dtype='float32'))


#     # convert gaslist into fortran array of ascii strings for fortran code 
#     gasnames = np.empty((len(gaslist), 10), dtype='c')
#     for i in range(0,len(gaslist)):
#         gasnames[i,0:len(gaslist[i])] = gaslist[i]

#     gasnames = np.asfortranarray(gasnames,dtype='c')
  

#     # get the basic framework from water list
#     rawwavenum, inpress, inlinetemps, inlinelist = pickle.load(open(lists[0], "rb"))

#     wn1 = 10000. / w2
#     wn2 = 10000. / w1
#     inwavenum = np.asfortranarray(rawwavenum[np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1)))],dtype='float64')
 
#     nwave = inwavenum.size

#     return inlinetemps,inwavenum,gasnames,gasmass,nwave




# Names treated as the main CH4 isotopologue (case-insensitive, optional
# "iso_" prefix as in the gas lists, e.g. "iso_12C1H4").
CH4_NAMES = ("ch4", "12ch4", "12c1h4")
# Element symbols starting with C, removed before looking for C and H in a
# name, so metal hydrides such as CrH and CaH are not taken for hydrocarbons.
_NON_CARBON = ("cr", "ca", "cs", "cl", "cu")


def _base_gasname(name):
    low = str(name).strip().lower()
    return low[4:] if low.startswith("iso_") else low


def is_ch4_name(name):
    """True for the main CH4 isotopologue: ch4, 12ch4, 12C1H4 (any case)."""
    return _base_gasname(name) in CH4_NAMES


def _looks_like_hydrocarbon(name):
    low = _base_gasname(name)
    for el in _NON_CARBON:
        low = low.replace(el, "")
    return "c" in low and "h" in low


def fortran_gasnames(gaslist, warn=True):
    """Gas names as a blank-padded array of 15-character strings for marv.

    The forward model adds CH4 Rayleigh scattering and H2-CH4 CIA only for
    the gas whose trim(name) is "ch4". Fortran's trim only removes blanks,
    so the names must be padded with blanks. (The previous version built a
    (ngas, 10) character array with np.empty: the bytes after each name
    were uninitialised memory, and f2py does not pass a 2-D character array
    as one name per row anyway, so CH4 was never recognised.)

    The main CH4 isotopologue, named ch4, 12ch4 or 12C1H4 (case-insensitive,
    optionally with an "iso_" prefix), is passed to the Fortran as "ch4".
    Other names are passed unchanged; they are not used for anything else,
    since opacities are matched to gases by position.

    Warnings (issued when the run is set up):
    * no CH4 found, but some names contain C and H (minor isotopologues such
      as iso_12ch3D or 13ch4, or other hydrocarbons): CH4 Rayleigh and CIA
      will not be included;
    * more than one CH4 match: the Fortran uses the last one.
    """
    names = []
    ch4 = []
    for g in gaslist:
        if is_ch4_name(g):
            ch4.append(str(g))
            names.append("ch4")
        else:
            names.append(str(g))
    if warn:
        import warnings
        if not ch4:
            similar = [str(g) for g in gaslist if _looks_like_hydrocarbon(g)]
            if similar:
                warnings.warn(
                    "CH4 not identified in gas list (expected ch4, 12ch4 or "
                    "12C1H4), so CH4 Rayleigh scattering and H2-CH4 CIA "
                    "opacities won't be included. Gases containing C and H: "
                    + ", ".join(similar) + ".")
        elif len(ch4) > 1:
            warnings.warn(f"Several gases match CH4 ({', '.join(ch4)}); the "
                          f"forward model uses the last one ({ch4[-1]}) for "
                          "CH4 Rayleigh scattering and H2-CH4 CIA.")
    return np.array([n.ljust(15) for n in names], dtype='S15')


def get_gasdetails(gaslist,w1,w2,xpath='../Linelists',xlist='gaslistR10K.dat'):

    ngas = len(gaslist)
    totgas = 0
    gasdata = []
    with open(xlist) as fa:
        # for line_aa in fa.readlines():
        #     if len(line_aa) == 0:
        #         break
        #     totgas = totgas +1 
        #     line_aa = line_aa.strip()
        #     gasdata.append(line_aa.split())
        
        for line_aa in fa:
            line_aa = line_aa.strip()
            if not line_aa:
                continue
            totgas += 1
            gasdata.append(line_aa.split())

    list1 = []
    for i in range(ngas):
        for j in range(len(gasdata)):
            if gasdata[j][1].lower() == gaslist[i].lower():
                list1.append(gasdata[j])

    if len(list1) < ngas:
        found = [x[1] for x in list1]
        missing = [g for g in gaslist if g.lower() not in [f.lower() for f in found]]
        raise ValueError(f"Could not find these gases in xlist: {missing}")

    lists = [xpath + i[3] for i in list1[0:ngas]]
    gasmass = np.asfortranarray(np.array([i[2] for i in list1[0:ngas]],dtype='float32'))
    
    # gas names for the Fortran code (blank padded; see fortran_gasnames)
    gasnames = fortran_gasnames(gaslist)


    if gasdata[0][3].endswith(".pic"):

        # get the basic framework from water list
        rawwavenum, inpress, inlinetemps, inlinelist = pickle.load(open(lists[0], "rb"))

        wn1 = 10000. / w2
        wn2 = 10000. / w1
        inwavenum = np.asfortranarray(rawwavenum[np.where(np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1)))],dtype='float64')

        nwave = inwavenum.size


    elif gasdata[0][3].endswith(".hdf5"):

        wn1 = 10000.0 / w2
        wn2 = 10000.0 / w1

        # Open first file to define grids
        with h5py.File(lists[0], 'r') as hf:
            g = get_newformat_HDF5(hf, gaslist[0], filename=lists[0])

            rawwavenum = np.array(g['nu'], dtype='float64')   # cm^-1
            inlinetemps = np.array(g['T'], dtype='float32')   # K

        mask = np.logical_not(np.logical_or(rawwavenum[:] > wn2, rawwavenum[:] < wn1))
        inwavenum = np.asfortranarray(rawwavenum[mask], dtype='float64')
        nwave = inwavenum.size


    return inlinetemps,inwavenum,gasnames,gasmass,nwave




class ArgsGen:
    """
    A class to generate and manage forward model arguments.
    
    Parameters
    ----------
    re_params : object
        Object containing retrieval parameters.
    model : object
        Object containing the model configuration.
    instrument : Instrument
        Instrument class containing instrument specifications.
    obspec : object
        Observation spectra object.
    
    Attributes
    ----------
    gases_myP : list
        Processed gas list at pressures.
    chemeq : bool
        Chemical equilibrium flag.
    dist : float
        Distance to the object.
    gasnames: np.ndarray of 'S15'
        Gas names, blank padded for the Fortran (see fortran_gasnames)
    gasmass: float
        List of molecular masses for gases
    do_clouds : bool
        Whether clouds are considered.
    cloudflag : int
        powerlaw, grey, or MIE cloud 
    inlinetemps : np.array
        Inline temperatures from opacities.
    coarsePress : np.array
        Coarse pressure grid.
    press : np.array
        Fine pressure grid.
    inwavenum : np.array
        Input wave numbers.
    linelist : list
        Line list for the opacities.
    cia : np.array
        CIA data array.
    ciatemps : np.array
        CIA temperature grid.
    use_disort : bool
        DISORT flag for radiative transfer.
    fwhm : float
        Full width at half maximum for the instrument.
    obspec : object
        Observation spectra.
    proftype : int
        Profile type.
    do_fudge : bool
        Fudge factor flag.
    prof : np.array
        Atmospheric profile.
    do_bff : bool
        BFF flag.
        Enable do_bff when the atmospheric P–T profile reaches temperatures
        where H⁻ bound-free and H/e⁻ free-free continuum opacity may become significant,
        particularly in hot photospheric layers (∼2000−3000+ K).
    bff_raw : np.array
        Raw BFF grid.
    ceTgrid : np.array
        Chemical equilibrium temperature grid.
    metscale : np.array
        Metallicity scaling grid.
    coscale : np.array
        Carbon-to-oxygen ratio scaling grid.
    
    Methods
    -------
    generate()
        Generate the required model arguments.
    """

    def __init__(self, re_params, model, instrument, obspec,Mass_priorange=[1.0,80.0],R_priorange=[0.5,2.0]):
        self.re_params = re_params
        self.model = model
        self.instrument = instrument
        self.obspec = obspec
        self.Mass_priorange= Mass_priorange
        self.R_priorange= R_priorange
        self.num_coarsePress = re_params.num_coarsePress
        self.num_finePress = re_params.num_finePress

        # Generate all necessary model arguments on initialization
        self.generate()

    def generate(self):
        # Set up pressure grids in log(bar)

        logcoarsePress = np.linspace(-4.0, 2.4, self.num_coarsePress)
        logfinePress = np.linspace(-4.0, 2.4, self.num_finePress)

        # Pressure in bar
        self.coarsePress = pow(10, logcoarsePress)
        self.press = pow(10, logfinePress)
        
        # model parameters
        self.dist = self.model.dist
        self.dist_err = self.model.dist_err
        self.use_disort = self.model.use_disort
        self.xpath = self.model.xpath
        self.xlist = self.model.xlist
        self.malk = self.model.malk
        self.do_fudge = self.model.do_fudge
        self.pfile = self.model.pfile
        self.do_bff = self.model.do_bff
        self.do_scales= self.model.do_scales
        self.do_shift= self.model.do_shift
        self.do_conv= self.model.do_conv
        self.chemeq = self.re_params.chemeq
   
        if self.chemeq==0:
            # Process gas list
            self.gaslist = list(self.re_params.dictionary['gas'].keys())
            gaslist_lower = [gas.lower() for gas in self.gaslist]
            
            if gaslist_lower[-1] == 'k_na':
                self.gaslist = list(self.gaslist[:-1]) + ['k', 'na']
            elif gaslist_lower[-1] == 'k_na_cs':
                self.gaslist = list(self.gaslist[:-1]) + ['k', 'na', 'cs']
        else:
            self.gaslist = self.re_params.gaslist

        
        # Retrieve instrument parameters
        self.fwhm = self.instrument.fwhm
        self.w1, self.w2 = self.instrument.wavelength_range
        self.R = self.instrument.R
        self.wl = self.instrument.wl
        self.logf_flag = self.instrument.logf_flag #!!!!!!!!!!!!!!!!
        self.scales = self.instrument.scales
        self.conv_mode = self.instrument.conv_mode
        
        # Profile type and cloud parameters
        self.proftype = self.re_params.ptype

        
        # Get cloud data
        if self.re_params.dictionary['cloud']:
            self.cloudname_set,self.cloud_opaname,self.cloudmap,self.cloudsize=cloud_para_gen(self.re_params.dictionary)

            # Mie optical data of the clouds actually used. All files must
            # share one wavelength and radius grid, which is taken from the
            # first of them. (H2O.mieff is read for the grid only when there
            # are no Mie clouds, as before.)
            mie = {}
            for i in range(len(self.cloudname_set)):
                val = self.cloudname_set[i]
                if isinstance(val, str) and 'Mie' in val:
                    cloudspecies = re.sub(r'_\d+(?=\.mieff$)', '',self.cloudname_set[i].split('--', 1)[1])
                    if cloudspecies not in mie:
                        mie[cloudspecies] = get_clouddata(cloudspecies, self.model.cloudpath)
                    mie[i] = mie[cloudspecies]
            if mie:
                first = next(iter(mie))
                _, self.miewave, self.mierad = mie[first]
                for name, (_, mw, mr) in mie.items():
                    if isinstance(name, str) and (
                            np.shape(mw) != np.shape(self.miewave) or np.shape(mr) != np.shape(self.mierad)
                            or not np.allclose(mw, self.miewave) or not np.allclose(mr, self.mierad)):
                        raise ValueError(
                            f"Mie file {name} has a different wavelength/radius grid from {first}; "
                            "all Mie clouds in a run must share one grid")
            else:
                _, self.miewave, self.mierad = get_clouddata('H2O.mieff', self.model.cloudpath)
            # Initialize clouddata as a nested list to hold arrays
            self.cloudata = np.zeros((len(self.cloudname_set), 3, len(self.miewave), len(self.mierad)), order='F')

            for i in range(len(self.cloudname_set)):
                if i in mie:
                    self.cloudata[i] = np.asfortranarray(mie[i][0])
                            
        if not self.re_params.dictionary['cloud']:
            self.miewave = np.array([])
            self.mierad = np.array([])
            #self.cloudata = None
            self.cloudata=np.zeros((0,0), dtype=float)
            self.cloud_opaname = []
            self.cloudsize = []
            self.cloudmap = np.zeros((1, 1), dtype=int)


        # Generate temperature profile
        self.prof = np.full(13, 100.0)
        if self.proftype == 9:
            logmodP,modT = np.loadtxt(self.pfile,skiprows=0,usecols=(0,1),unpack=True)
            tfit = InterpolatedUnivariateSpline(logmodP,modT,k=1)
            self.prof = tfit(np.log10(self.coarsePress))
        
        # Get opacities, CIA data
        self.inlinetemps,self.inwavenum,self.gasnames,self.gasmass,self.nwave=get_gasdetails(self.gaslist, self.w1, self.w2,self.xpath, self.xlist)

        # set up the CIA arrays.
        # Current table has 198 temperatures, 1000 wavepoints
        self.nciatemps = 198
        self.nciawave =  1000
        self.ciatemps = np.asfortranarray(np.zeros(self.nciatemps), dtype='float32')
        self.cia = np.asfortranarray(np.zeros([4,self.nciatemps,self.nwave]),dtype='float32')
        ciamod.read_cia(self.model.cia_path, self.nciawave,self.inwavenum,self.cia,self.ciatemps)
        
        # BFF and Chemical grids.  Keep the legacy solar-metallicity loader
        # unless this retrieval explicitly requests perturbed H- and met.
        perturb_hminus = self.re_params.dictionary.get(
            'hminus', {}).get('enabled', False)
        if perturb_hminus and self.chemeq != 0:
            raise ValueError(
                "H- perturbation is only supported with free chemistry (chemeq=0)")
        if perturb_hminus and not self.do_bff:
            raise ValueError("H- perturbation requires do_bff=1")
        bff_sorter = sort_bff_and_CE_met if perturb_hminus else sort_bff_and_CE
        if perturb_hminus:
            (self.bff_raw, self.ceTgrid, self.Pgrid, self.metscale,
             self.coscale, self.gases_myP) = bff_sorter(
                self.chemeq, self.model.chem_eq_table_path, self.press,
                self.gaslist)
        else:
            (self.bff_raw, self.ceTgrid, self.metscale, self.coscale,
             self.gases_myP) = bff_sorter(
                self.chemeq, self.model.chem_eq_table_path, self.press,
                self.gaslist)
            self.Pgrid = None
        if perturb_hminus:
            fixed_co = self.re_params.dictionary['hminus']['fixed_co']
            if not self.coscale[0] <= fixed_co <= self.coscale[-1]:
                raise ValueError(
                    f"fixed H- C/O={fixed_co} is outside the CE grid "
                    f"[{self.coscale[0]}, {self.coscale[-1]}]")
            fixed_met = self.re_params.dictionary['hminus'].get('fixed_met')
            if fixed_met is not None and not (
                    self.metscale[0] <= fixed_met <= self.metscale[-1]):
                raise ValueError(
                    f"fixed H- metallicity={fixed_met} is outside the CE grid "
                    f"[{self.metscale[0]}, {self.metscale[-1]}]")
        
    def __str__(self):

        if self.re_params.dictionary['cloud']:
            return f"""
            ArgsGen Model Parameters:
            -------------------------
            Distance: {self.dist} (Error: {self.dist_err})
            Chemical Equilibrium: {self.chemeq}
            FWHM: {self.fwhm}
            Wavelength Range: {self.w1} - {self.w2}
            DISORT Flag: {self.use_disort}
            do_fudge {self.do_fudge}
            do_bff: {self.do_bff}
            Profile Type: {self.proftype}
            Gas List: {self.gaslist}
            cloudname_set: {self.cloudname_set}
            cloud_opaname: {self.cloud_opaname}
            cloudmap: {self.cloudmap}
            cloudsize: {self.cloudsize}
            cloudata: {self.cloudata}
            Metallicity Scale: {self.metscale}
            C/O Ratio Scale: {self.coscale}
            Coarse Pressure Grid: {self.coarsePress}
            """
        else:
            return f"""
            ArgsGen Model Parameters:
            -------------------------
            Distance: {self.dist} (Error: {self.dist_err})
            Chemical Equilibrium: {self.chemeq}
            FWHM: {self.fwhm}
            Wavelength Range: {self.w1} - {self.w2}
            DISORT Flag: {self.use_disort}
            do_fudge {self.do_fudge}
            do_bff: {self.do_bff}
            Profile Type: {self.proftype}
            Gas List: {self.gaslist}
            Metallicity Scale: {self.metscale}
            C/O Ratio Scale: {self.coscale}
            Coarse Pressure Grid: {self.coarsePress}
            """

        # Temperature Profile: {self.prof}
        # Inlined Temperatures: {self.inlinetemps}
        # Line List: {self.linelist}
        # CIA Data: {self.cia}
        # CIA Temperatures: {self.ciatemps}
        # BFF Raw Grid: {self.bff_raw}
        # Fine Pressure Grid: {self.press}
        # Chemical Grid T: {self.ceTgrid}
        # cloudflag: {self.cloudflag}



def get_endchain(runname,fin,results_path='./'):
    """
    Retrieve and process the final MCMC chain from a run.

    Parameters
    ----------
    runname : str
        Base name of the run to load.
    fin : int
        Flag indicating whether the run finished:
        - 1: Finished run (load .pk1 file)
        - 0: Unfinished run (load snapshot)
    results_path : str, optional
        Path to the folder containing the saved chains (default is './').

    Returns
    -------
    flatendchain : np.ndarray
        Flattened chain of the last 2000 iterations (n_samples x ndim).
    flatendprobs : np.ndarray
        Flattened log-probabilities corresponding to `flatendchain`.
    ndim : int
        Number of parameters in the chain.

    Notes
    -----
    - Prints maximum likelihood values overall and for the last 2K iterations.
    - Prints mean autocorrelation time for finished chains.
    - Supports both emcee version <3.0 and 3.0rc2.
    - If the chain has fewer than 2000 iterations, slices will adjust automatically.
    """
        
    if (fin == 1):
        pic = results_path+runname+".pk1"
        sampler = pickle_load(pic)
        nwalkers = sampler.chain.shape[0]
        niter = sampler.chain.shape[1]
        ndim = sampler.chain.shape[2]
        nstart = max(niter-2000, 0)
        flatprobs = sampler.lnprobability[:,:].reshape((-1))
        max_like = flatprobs[np.argmax(flatprobs)]
        print("maximum likelihood = ", max_like)
        flatendchain = sampler.chain[:,nstart:,:].reshape((-1,ndim))
        if (emcee.__version__ == '3.0rc2'):
            flatendprobs = sampler.lnprobability[nstart:,:].reshape((-1))
        else:
            flatendprobs = sampler.lnprobability[:, nstart:].reshape((-1))
        theta_max_end = flatendchain[np.argmax(flatendprobs)]
        max_end_like = np.amax(flatendprobs)
        print("maximum likelihood in final 2K iterations= ", max_end_like)
        print("Mean autocorrelation time: {0:.3f} steps"
              .format(np.mean(sampler.get_autocorr_time(discard=0,c=10,quiet=True))))

    elif(fin ==0):
        pic = results_path+runname+"_snapshot.pic"
        chain,probs = pickle_load(pic)
        nwalkers = chain.shape[0]
        ntot = chain.shape[1]
        ndim = chain.shape[2]
        niter = int(np.count_nonzero(chain) / (nwalkers*ndim))
        # Only the first niter steps are filled; the rest of the preallocated
        # snapshot is zeros, so both chain and probs must stop at niter.
        nstart = max(niter-2000, 0)
        if (emcee.__version__ == '3.0rc2'):
            flatprobs = probs[:niter,:].reshape((-1))
        else:
            flatprobs = probs[:,:niter].reshape((-1))
        max_like = np.amax(flatprobs)
        print("Unfinished symphony. Number of successful iterations = ", niter)
        print("maximum likelihood = ", max_like)
        flatendchain = chain[:,nstart:niter,:].reshape((-1,ndim))
        if (emcee.__version__ == '3.0rc2'):
            flatendprobs = probs[nstart:niter,:].reshape((-1))
        else:
            flatendprobs = probs[:, nstart:niter].reshape((-1))
        theta_max_end = flatendchain[np.argmax(flatendprobs)]
        max_end_like = np.amax(flatendprobs)
        print("maximum likelihood in final 2K iterations= ", max_end_like)
    else:
        raise ValueError("File extension/flag `fin` not recognised. Must be 0 or 1.")
        
    return flatendchain, flatendprobs,ndim
    
def get_nchain(runname, start_iter, end_iter, results_path='./'):
    """
    Extract a segment of an MCMC chain from an unfinished run snapshot.
    Parameters
    ----------
    runname : str
        Base name of the run to load.
    start_iter : int
        First iteration to extract (0-indexed).
    end_iter : int
        Last iteration to extract (exclusive).
    results_path : str, optional
        Path to the folder containing the snapshot file (default './').

    Returns
    -------
    flat_chain_segment : np.ndarray
        Flattened chain for the selected iterations (n_samples x ndim).
    flat_probs_segment : np.ndarray
        Flattened log-probabilities corresponding to `flat_chain_segment`.
    ndim : int
        Number of parameters in the chain.

    Notes
    -----
    - Works only with unfinished run snapshots (`*_snapshot.pic`).
    - Supports both emcee <3.0 and 3.0rc2 for reshaping probabilities.
    - Prints maximum likelihood overall and for the selected iteration segment.
    """
    #if fin == 0:
    pic = results_path + runname + "_snapshot.pic"
    chain, probs = pickle_load(pic)
        
    nwalkers, ntot, ndim = chain.shape
    niter = int(np.count_nonzero(chain) / (nwalkers * ndim))
        
    if start_iter < 0 or end_iter > niter or start_iter >= end_iter:
        raise ValueError("Invalid iteration range specified.")
        
    print(f"Extracting iterations {start_iter} to {end_iter}")
        
    flatprobs = probs.reshape(-1)
    max_like = flatprobs[np.argmax(probs)]
    print("Unfinished symphony. Number of successful iterations =", niter)
    print("Maximum likelihood =", max_like)
        
    flat_chain_segment = chain[:, start_iter:end_iter, :].reshape((-1, ndim))
        
    if emcee.__version__ == '3.0rc2':
        flat_probs_segment = probs[start_iter:end_iter, :].reshape((-1))
    else:
        flat_probs_segment = probs[:, start_iter:end_iter].reshape((-1))
        
    theta_max_segment = flat_chain_segment[np.argmax(flat_probs_segment)]
    max_segment_like = np.amax(flat_probs_segment)
    print("Maximum likelihood in selected iterations =", max_segment_like)
    #else:
     #   raise ValueError("File extension not recognised")
        
    return flat_chain_segment, flat_probs_segment, ndim



class MacOSFile(object):

    def __init__(self, f):
        self.f = f

    def __getattr__(self, item):
        return getattr(self.f, item)

    def read(self, n):
        # print("reading total_bytes=%s" % n, flush=True)
        if n >= (1 << 31):
            buffer = bytearray(n)
            idx = 0
            while idx < n:
                batch_size = min(n - idx, 1 << 31 - 1)
                # print("reading bytes [%s,%s)..." % (idx, idx + batch_size), end="", flush=True)
                buffer[idx:idx + batch_size] = self.f.read(batch_size)
                # print("done.", flush=True)
                idx += batch_size
            return buffer
        return self.f.read(n)

    def write(self, buffer):
        n = len(buffer)
        print("writing total_bytes=%s..." % n, flush=True)
        idx = 0
        while idx < n:
            batch_size = min(n - idx, 1 << 31 - 1)
            print("writing bytes [%s, %s)... " % (idx, idx + batch_size), end="", flush=True)
            self.f.write(buffer[idx:idx + batch_size])
            print("done.", flush=True)
            idx += batch_size


def pickle_dump(obj, file_path):
    with open(file_path, "wb") as f:
        return pickle.dump(obj, MacOSFile(f), protocol=pickle.HIGHEST_PROTOCOL)


def pickle_load(file_path):
    with open(file_path, "rb") as f:
        return pickle.load(MacOSFile(f))
    


def get_cloud_params(dic):
    cloud = []
    cloud_values = []
    if 'cloud' in dic:
        if 'fcld' in dic['cloud']:
            cloud.append('fcld')
            cloud_values.append(dic['cloud']['fcld']['initialization'])
        for patch_key in dic['cloud']:
            if patch_key.startswith('patch'):
                for cloud_key in dic['cloud'][patch_key]:
                    for param_key in dic['cloud'][patch_key][cloud_key]['params']:
                        cloud.append(f"{param_key}")
                        cloud_values.append(dic['cloud'][patch_key][cloud_key]['params'][param_key]['initialization'])

    unique_params = {}
    for param, value in zip(cloud, cloud_values):
        if param not in unique_params:
            unique_params[param] = value
    return list(unique_params.keys())
