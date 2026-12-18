Getting started
===============

A retrieval is configured by two objects:

``Retrieval_params``
   What is retrieved: sampler (``mcmc``, ``multinest``, or
   ``nautilus``), chemistry, gases, vertical profiles,
   P–T profile, clouds, patches, and nuisance parameters.

``ModelConfig``
   Model inputs and numerical choices: data, distance, opacity paths,
   pressure and wavelength grids, convolution, and radiative transfer.

Configuration overview
----------------------

A cloud-free configuration (it does not run a model; for that see
:doc:`quickstart`). Example drivers are in ``examples/G570D_emcee`` and
``examples/G570D_nested``; adapt their imports, paths, and outputs before use.

.. code-block:: python

   import utils

   gaslist = ["h2o", "co", "co2", "ch4", "nh3", "h2s", "k", "na"]

   re_params = utils.Retrieval_params(
       samplemode="mcmc",
       chemeq=0,
       gaslist=gaslist,
       gastype_list=["U"] * len(gaslist),
       do_fudge=1,
       ptype=1,
       do_clouds=0,
       npatches=1,
       cloud_name=["clear"],
       cloud_type=["None"],
       cloudpatch_index=[[1]],
       particle_dis=["None"],
   )

   model_config = utils.ModelConfig(
       samplemode="mcmc",
       do_fudge=1,
       cloudpath="../Clouds/",
   )

How a model evaluation flows
----------------------------

.. code-block:: text

   parameter vector
        |
        +-- P–T parameters ------> TPmod.set_prof
        +-- gas parameters ------> uniform / non-uniform / equilibrium VMR
        +-- cloud parameters ----> cloud_dic_new.cloud_unpack + atlas
        |
        +-- opacity + radiative transfer ----> model spectrum
        +-- instrument processing -----------> likelihood

Configuration checklist
-----------------------

* Keep ``gaslist`` and ``gastype_list`` in the same order and length.
* Choose a ``ptype`` whose parameters and priors suit the object.
* Give each cloud matching entries in ``cloud_name``, ``cloud_type``,
  ``cloudpatch_index``, and ``particle_dis``.
* Pressure is in bar throughout.
* Pressure parameters whose names begin with ``logp`` (cloud base/top,
  transitions) are sampled as :math:`\log_{10}(P/\mathrm{bar})`.
* Inspect ``re_params.dictionary`` before an expensive run; it is the
  authoritative, ordered parameter vector.

Next steps
----------

* :doc:`model_components/temperature_pressure`
* :doc:`model_components/gases`
* :doc:`model_components/clouds`
* :doc:`retrieval_workflow`
