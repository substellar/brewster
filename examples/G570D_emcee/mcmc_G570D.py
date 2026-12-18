#!/usr/bin/env python
"""MCMC Retrieval Setup Template"""
import os 
import numpy as np
import utils
import retrieval_run
import settings


__author__ = "Fei Wang"
__copyright__ = "Copyright 2024 - Fei Wang"
__credits__ = ["Fei Wang", "Ben Burningham"]
__license__ = "GPL"
__version__ = "0.2"  
__maintainer__ = ""
__email__ = ""
__status__ = "Development"


# Define basic instrument parameters
wavelength_range=[1.0,2.5]      # Wavelength coverage in microns
Rfile = './examples/example_data/G570D_R_file.txt'  # File with resolving power data
obspec = np.asfortranarray(np.loadtxt("examples/example_data/G570D_2MHcalib.dat",dtype='d',unpack='true'))

chemeq=0
gaslist =  ['h2o','co','co2','ch4','nh3','h2s','k','na']
gastype_list=['U','U','U','U','U','U','U','U']

ptype=1
do_clouds=0
cloudpath=None
npatches=1
cloud_name=['clear']
cloud_type=['None']
cloudpatch_index=[[1]]
particle_dis=['None']


do_fudge=1
samplemode='mcmc'
# samplemode='multinest'

instrument_instance = utils.Instrument(wavelength_range=wavelength_range, R_file=Rfile,obspec=obspec)
# Create retrieval parameter object, the deafault vrad and vsini are false.
re_params = utils.Retrieval_params(samplemode=samplemode, chemeq=chemeq, gaslist=gaslist,
    gastype_list=gastype_list,do_fudge=do_fudge, ptype=ptype, do_clouds=do_clouds,
    npatches=npatches, cloud_name=cloud_name, cloud_type=cloud_type,
    cloudpatch_index=cloudpatch_index, particle_dis=particle_dis,
    instrument=instrument_instance,vrad=False,vsini=False,fwhm=None)

model_config_instance = utils.ModelConfig(samplemode, do_fudge, cloudpath=cloudpath)
io_config_instance = utils.IOConfig()


io_config_instance.outdir="/path/to/results/"  # Keep the trailing slash.
io_config_instance.runname='V2_G570D_test'
io_config_instance.update_dictionary()


model_config_instance.dist= 5.84
model_config_instance.xlist ='data/gaslistR10K.dat'
model_config_instance.xpath ='../../Linelists/'
model_config_instance.do_bff=0
model_config_instance.niter=30000
model_config_instance.update_dictionary()



re_params.dictionary['gas']['h2o']['params']['log_abund']['MC_init_dis']=['normal',-3.5,0.5]
re_params.dictionary['gas']['nh3']['params']['log_abund']['MC_init_dis']=['normal',-8.0,0.5]
re_params.dictionary['gas']['h2s']['params']['log_abund']['MC_init_dis']=['normal',-8.0,0.5]
re_params.dictionary['gas']['K_Na']['params']['log_abund']['MC_init_dis']=['normal',-5.5,0.5]
re_params.dictionary['refinement_params']['params']['logg']['MC_init_dis']=['normal',4.9,0.1]


args_instance = utils.ArgsGen(re_params,model_config_instance,instrument_instance,obspec)
settings.init(args_instance)
retrieval_run.brewster_reterieval_run(re_params,model_config_instance,io_config_instance)

