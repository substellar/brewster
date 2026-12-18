#!/usr/bin/env python

""" Module of processes to set up the retrieval"""
from __future__ import print_function
import time
import numpy as np
import scipy as sp
import emcee
import os
import sys
import pickle
from builtins import str
from builtins import range
import utils
from schwimmbad import MPIPool
import pymultinest as mn
import mpi4py
from mpi4py import MPI
import test_module
import settings
import Priors


__author__ = "Fei Wang"
__copyright__ = "Copyright 2024 - Fei Wang"
__credits__ = ["Fei Wang", "Ben Burningham"]
__license__ = "GPL"
__version__ = "0.2"  
__maintainer__ = ""
__email__ = ""
__status__ = "Development"


def tolerance_parameter_customized_distribution(x):
    args_instance=settings.runargs
    return np.log10((np.random.rand(x)* (max(args_instance.obspec[2,:]**2)*(0.1 - 0.01))) + (0.01*min(args_instance.obspec[2,10::3]**2))) 


def brewster_reterieval_run(re_params,model_config_instance,io_config_instance):
    """
    Main driver routine for running a Brewster atmospheric retrieval.

    This function sets up shared-memory MPI infrastructure, loads opacities
    and cloud data, initializes samplers, and runs an MCMC (emcee),
    MultiNest or nautilus retrieval depending on `re_params.samplemode`.

    Parameters
    ----------
    re_params : object
        Retrieval parameter container holding model dictionary, priors, and sample mode.
    model_config_instance : object
        Configuration object controlling sampler dimensions, walkers, iterations, etc.
    io_config_instance : object
        I/O configuration (output directory, run name, pickle options, filenames).
    # instrument_instance : object
    #     Configuration object controlling observational data, R_file, etc.
      

    Notes
    -----
    - Uses MPI shared memory to distribute large opacity and CIA arrays efficiently.
    - Supports two sampling modes:
        * 'mcmc'     → emcee EnsembleSampler with MPIPool
        * 'multinest' → PyMultiNest nested sampling
        * 'nautilus' → nautilus nested sampling with MPIPool, same unit-cube priors as MultiNest
    - Writes periodic snapshots and diagnostics during MCMC runs.
    """


    args_instance=settings.runargs
    all_params,all_params_values =utils.get_all_parametres(re_params.dictionary)

    # ------------------------------------------------------------------
    # MPI INITIALIZATION AND SHARED MEMORY SETUP
    # ------------------------------------------------------------------
    # Now we set up the MPI bits
    world_comm = MPI.COMM_WORLD
    node_comm = world_comm.Split_type(MPI.COMM_TYPE_SHARED)
    rank = node_comm.Get_rank()

    # set up shared memory array for cia
    settings.cia, _ = utils.shared_memory_array(rank, node_comm, (4,args_instance.ciatemps.size,args_instance.nwave), datatype='f')

    if (rank == 0):
        # cia = np.asfortranarray(np.empty((4,ciatemps.size,nwave)),dtype='float32')
        settings.cia[:,:,:] = args_instance.cia
    delattr(args_instance, 'cia')



    # set up shared memory array for linelist
    ngas = len(args_instance.gaslist)
    npress= args_instance.press.size
    ntemps = args_instance.inlinetemps.size
    settings.linelist, _ = utils.shared_memory_array(rank, node_comm, (ngas,npress,ntemps,args_instance.nwave), datatype='f')

    if (rank == 0):
    # Now we'll get the opacity files into an array
        settings.linelist[:,:,:,:] = utils.get_opacities(args_instance.gaslist,args_instance.w1,args_instance.w2,args_instance.press,args_instance.xpath,args_instance.xlist,args_instance.malk)

    #send empty clouddata (clear atmosphere) to settings for model_spec calculation
    settings.cloudata=args_instance.cloudata

    # set up shared memory array for clouddata
    if hasattr(args_instance, "cloudata") and args_instance.cloudata.size > 0:
        ncloud = len(args_instance.cloudname_set)
        nmiewave= args_instance.miewave.size
        nmierad= args_instance.mierad.size
        settings.cloudata, _ = utils.shared_memory_array(rank, node_comm, (ncloud,3,nmiewave,nmierad))

        if (rank == 0):
        # Now we'll get the opacity files into an array
            settings.cloudata[:,:,:,:] = args_instance.cloudata
        delattr(args_instance, 'cloudata')


    world_comm.Barrier()


    if world_comm.Get_rank() == 0:
        if not os.path.exists(f"{io_config_instance.outdir}"):
            os.makedirs(f"{io_config_instance.outdir}", exist_ok=True)

        # Write the arguments to a pickle if needed
        if (io_config_instance.make_arg_pickle > 0):
            pickle.dump(args_instance,open(io_config_instance.outdir+io_config_instance.runname+"_runargs.pic","wb"))
            pickle.dump((settings.linelist,settings.cia),open(io_config_instance.outdir+io_config_instance.runname+"_opacities.pic","wb"))

            # if hasattr(args_instance, "cloudata") and args_instance.cloudata.size > 0:
            if hasattr(settings, "cloudata") and settings.cloudata.size > 0:
                pickle.dump((settings.cloudata),open(io_config_instance.outdir+io_config_instance.runname+"_cloudata.pic","wb"))

            with open(io_config_instance.outdir+io_config_instance.runname+'_configs.pic', 'wb') as file:
                pickle.dump({
                    're_params': re_params,
                    'model_config': model_config_instance,
                    'io_config': io_config_instance
                }, file)

    world_comm.Barrier()
    if io_config_instance.make_arg_pickle == 1:
        sys.exit()

        
    # ------------------------------------------------------------------
    # MCMC MODE (emcee)
    # ------------------------------------------------------------------

    if re_params.samplemode=='mcmc':

        model_config_instance.ndim=len(all_params)
        model_config_instance.nwalkers=len(all_params)*16

        r2d2 = (71492e3)**2. / (model_config_instance.dist * 3.086e+16)**2.
        re_params.dictionary['refinement_params']['params']['r2d2']['MC_init_dis']=['normal', r2d2, 0.1*r2d2]

        for i in range(len(all_params)):
            if all_params[i].startswith('tolerance_parameter'):
                re_params.dictionary['refinement_params']['params'][all_params[i]]['MC_init_dis']=['customized',tolerance_parameter_customized_distribution]

        if model_config_instance.fresh == 0:
            p0=utils.MC_P0_gen(re_params.dictionary,model_config_instance,args_instance)

        elif (model_config_instance.fresh!= 0):
            fname=io_config_instance.chaindump
            pic=pickle.load(open(fname,'rb'))
            p0=pic
            # if (model_config_instance.fresh == 2):
            #     gaslist = list(re_params.dictionary['gas'].keys())
            #     gastype_values = [info['gastype'] for key, info in re_params.dictionary['gas'].items() if 'gastype' in info]
            #     gas=[]
            #     for i in range(len(gaslist)):
            #         gas.append(gaslist[i])
            #         if  gastype_values[i]=='N':
            #             gas.append("p_ref_%s"%gaslist[i])
            #             gas.append("alpha_%s"%gaslist[i])
            #     for i in range(len(gas)):
            #         p0[:,i] = (np.random.rand(model_config_instance.nwalkers).reshape(model_config_instance.nwalkers)*0.5) + p0[:,i]
                    
                    
        # Now we set up the MPI bits
        pool = MPIPool()
        if not pool.is_master():
            pool.wait()
            sys.exit()

        sampler = emcee.EnsembleSampler(model_config_instance.nwalkers, model_config_instance.ndim,test_module.lnprob,args=(re_params,),pool=pool)
        # '''
        # run the sampler
        print("running the sampler")
        clock = np.empty(80000)
        k = 0
        times = open(io_config_instance.rfile, "w")
        times.close()
        if io_config_instance.runtest == 0 and model_config_instance.fresh == 0:
            pos, prob, state = sampler.run_mcmc(p0,model_config_instance.nburn)
            sampler.reset()
            p0 = pos
        for result in sampler.sample(p0, iterations=model_config_instance.niter):
            clock[k] = time.perf_counter()
            if k > 1:
                tcycle = clock[k] - clock[k-1]
                times = open(io_config_instance.rfile, "a")
                times.write("*****TIME FOR CYCLE*****\n")
                times.write(str(tcycle))
                times.close()
            k = k+1
            position = result.coords
            f = open(io_config_instance.statfile, "w")
            f.write("****Iteration*****")
            f.write(str(k))
            f.write("****Reduced Chi2*****")
            f.write(str(result.log_prob * -2.0/(args_instance.obspec.shape[1] / 3.0)))
            f.write("****Accept Fraction*****")
            f.write(str(sampler.acceptance_fraction))
            f.write("*****Values****")
            f.write(str(result.coords))
            f.close()

            if (k==10 or k==1000 or k==1500 or k==2000 or k==2500 or k==3000 or k==3500 or k==4000 or k==4500 or k==5000 or k==6000 or k==7000 or k==8000 or k==9000 or k==10000 or k==11000 or k==12000 or k==15000 or k==18000 or k==19000 or k==20000 or k==21000 or k==22000 or k==23000 or k==24000 or k==25000 or k==26000 or k==27000 or k==28000 or k==29000 or k == 30000 or k == 35000 or k == 40000 or k == 45000 or k == 50000 or k == 55000 or k == 60000 or k == 65000):
                chain=sampler.chain
                lnprob=sampler.lnprobability
                output=[chain,lnprob]
                pickle.dump(output,open(io_config_instance.outdir+io_config_instance.picdump,"wb"),protocol=4)
                pickle.dump(chain[:,k-1,:], open(io_config_instance.chaindump,'wb'))



        # get rid of problematic bit of sampler object
        del sampler.__dict__['pool']


        def save_object(obj, filename):
            with open(filename, "wb") as output:
                pickle.dump(obj, output, pickle.HIGHEST_PROTOCOL)

        pool.close()
        save_object(sampler, io_config_instance.outdir+io_config_instance.finalout)

    # ------------------------------------------------------------------
    # MULTINEST MODE
    # ------------------------------------------------------------------
    if re_params.samplemode=='multinest':

        model_config_instance.ndim=len(all_params)
        model_config_instance.nparam=len(all_params)
        
        def initialize_mnest():
            mnest_args = {'LogLikelihood':'',
                            'Prior':'',
                            'n_dims':0,
                            'n_params':0,
                            'n_clustering_params':None,
                            'wrapped_params':None,
                            'importance_nested_sampling':True,
                            'multimodal':True,
                            'const_efficiency_mode':False,
                            'n_live_points':400,
                            'evidence_tolerance':0.5,
                            'sampling_efficiency':0.8,
                            'n_iter_before_update':100,
                            'null_log_evidence':-1.e90,
                            'max_modes':100,
                            'mode_tolerance':-1.e90,
                            'outputfiles_basename':'',
                            'seed':-1,
                            'verbose':True,
                            'resume':True,
                            'context':0,
                            'write_output':True,
                            'log_zero':-1.e100,
                            'max_iter':0,
                            'init_MPI':False,
                            'dump_callback':None}
            return mnest_args


        # Create the LogLikelihood function with additional parameters
        def log_likelihood_call(re_params):
            def log_likelihood(cube, ndim, nparams):
                theta=cube[:ndim]
                lnLik=test_module.lnlike(theta,re_params)
                return lnLik
            return log_likelihood


        def prior_call(re_params):
            def prior(cube, ndim, nparams):
                theta = cube[:ndim]
                Priors_instance =Priors.Priors(theta,re_params,args_instance)
                phi = Priors_instance.priors 
                for i in range(ndim):
                    cube[i] = phi[i]  # Update cube with transformed values
            return prior



        mnest_args = initialize_mnest()
        mnest_args['n_params'] = model_config_instance.nparam
        mnest_args['n_dims'] = model_config_instance.ndim
        mnest_args['n_live_points'] = model_config_instance.n_live_points
        mnest_args['outputfiles_basename'] = io_config_instance.outdir+io_config_instance.runname
        
        mnest_args['LogLikelihood']= log_likelihood_call(re_params)
        mnest_args['Prior'] = prior_call(re_params)

        mnest_args['multimodal'] = model_config_instance.multimodal
        mnest_args['log_zero'] = model_config_instance.log_zero
        mnest_args['importance_nested_sampling']= model_config_instance.importance_nested_sampling
        mnest_args['sampling_efficiency']= model_config_instance.sampling_efficiency
        mnest_args['const_efficiency_mode']= model_config_instance.const_efficiency_mode
        mnest_args['evidence_tolerance']= model_config_instance.evidence_tolerance
        mnest_args['resume'] = model_config_instance.resume
        
        # ``pymultinest.run`` writes results to disk and normally returns None.
        # Read those files through Analyzer before reporting the evidence and
        # posterior parameter summaries.
        mn.run(**mnest_args)

        if world_comm.Get_rank() != 0:
            return

        analyzer = mn.Analyzer(
            n_params=model_config_instance.nparam,
            outputfiles_basename=mnest_args['outputfiles_basename'],
        )
        stats = analyzer.get_stats()
        posterior = analyzer.get_equal_weighted_posterior()
        samples = posterior[:, :model_config_instance.ndim]

        print()
        print(
            'evidence: %.1f +- %.1f'
            % (stats['global evidence'], stats['global evidence error'])
        )
        print()
        print('parameter values:')
        for col in samples.T:
            print('%.3f +- %.3f' % (col.mean(), col.std()))


    # ------------------------------------------------------------------
    # NAUTILUS MODE
    # ------------------------------------------------------------------
    if re_params.samplemode=='nautilus':
        # Imported here so MCMC/MultiNest runs do not need nautilus installed.
        from nautilus import Sampler

        model_config_instance.ndim=len(all_params)

        # Same unit-cube prior transform as MultiNest (Multinest_prior specs).
        # It runs on the master only; the PT/prior terms that MultiNest puts in
        # the likelihood (ptype 1 smoothing, ptype 4/7 checks) stay in lnlike.
        def nautilus_prior(cube):
            Priors_instance = Priors.Priors(cube, re_params, args_instance)
            return Priors_instance.priors

        # schwimmbad MPIPool, as for emcee: every rank has run the driver
        # script and holds the shared-memory opacities, so the workers can
        # evaluate lnlike. (mpi4py.futures.MPIPoolExecutor workers would not.)
        pool = MPIPool()
        if not pool.is_master():
            pool.wait()
            sys.exit()

        # Checkpoint file; resuming reuses it, so keep one file per run setup.
        checkpoint = io_config_instance.outdir+io_config_instance.runname+'_nautilus.h5'

        sampler = Sampler(nautilus_prior, test_module.lnlike,
                          n_dim=model_config_instance.ndim,
                          n_live=model_config_instance.n_live,
                          n_networks=model_config_instance.n_networks,
                          n_batch=model_config_instance.n_batch,
                          # keyword, not likelihood_args: nautilus puts positional
                          # args before theta, which would give lnlike(re_params, theta)
                          likelihood_kwargs={'re_params': re_params},
                          pool=pool,
                          filepath=checkpoint,
                          resume=model_config_instance.resume)

        print("running nautilus with %d workers, n_batch = %d" % (pool.size, sampler.n_batch))
        sampler.run(f_live=model_config_instance.f_live,
                    n_eff=model_config_instance.n_eff,
                    discard_exploration=model_config_instance.discard_exploration,
                    verbose=model_config_instance.verbose)

        pool.close()

        # Weighted posterior (physical parameters), plus an equal-weight draw
        # for quick looks. Use the weighted samples for final numbers.
        points, log_w, log_l = sampler.posterior()
        points_eq, _, log_l_eq = sampler.posterior(equal_weight=True)

        output = {'param_names': all_params,
                  'points': points,
                  'log_w': log_w,
                  'log_l': log_l,
                  'points_equal_weight': points_eq,
                  'log_l_equal_weight': log_l_eq,
                  'log_z': sampler.log_z,
                  'n_eff': sampler.n_eff,
                  'n_like': sampler.n_like}
        pickle.dump(output, open(io_config_instance.outdir+io_config_instance.runname+'_nautilus_posterior.pic', 'wb'))

        weights = np.exp(log_w - np.max(log_w))
        weights = weights / np.sum(weights)
        print()
        print('log evidence: %.2f' % sampler.log_z)
        print('effective sample size: %.0f, likelihood calls: %d' % (sampler.n_eff, sampler.n_like))
        print()
        print('parameter values (weighted mean +- std):')
        for i in range(len(all_params)):
            mean = np.sum(weights * points[:, i])
            std = np.sqrt(np.sum(weights * (points[:, i] - mean)**2))
            print('%s: %.3f +- %.3f' % (all_params[i], mean, std))
