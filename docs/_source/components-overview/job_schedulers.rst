.. _job_schedulers:

##############
Job schedulers
##############

POSYDON's command line tools write job scripts for a cluster's job scheduler:
``posydon-popsyn`` for population synthesis, ``posydon-setup-grid`` for MESA
grids and ``posydon-setup-pipeline`` for post-processing. The tools describe
their jobs independently of the scheduler, and a scheduler backend turns these
descriptions into job scripts. The available scheduler is:

- ``slurm``: SLURM (``sbatch``). This is the default.

The scheduler is selected, and its options are given, as follows:

.. list-table::
   :header-rows: 1
   :widths: 25 40 35

   * - Tool
     - Select the scheduler
     - Scheduler options
   * - ``posydon-popsyn setup``
     - ``scheduler = 'slurm'`` in the ``[scheduler]`` section of the
       population ini file
     - other keys in the ``[scheduler]`` section, e.g. ``exclude``
       (see :ref:`pop-params-guide`)
   * - ``posydon-setup-grid``
     - ``--submission-type slurm``
     - keys in the ``[slurm]`` (or ``[scheduler]``) ini section
   * - ``posydon-setup-pipeline``
     - ``SCHEDULER = 'slurm'`` in ``[account]``
     - upper case keys in ``[account]``, e.g. ``EXCLUDE``

Scheduler options are settings of the cluster rather than of a single job,
e.g. nodes to exclude. The general job settings (account, queue/partition,
walltime, email) keep their usual names. The submission scripts
(``slurm_submit.sh``, ``run_grid.sh`` and ``run_pipeline.sh``) chain the jobs
with the scheduler's dependencies.

``posydon-popsyn setup`` saves the job settings of a run in
``popsyn_jobs.json``. ``posydon-popsyn check`` uses this file to create rescue
jobs with the same settings; arguments given to ``check`` override them. For
runs set up before this file existed, ``check`` reads the settings from the
SLURM array script.


SLURM
=====

Each array task is a SLURM array task, started with ``srun``.

.. list-table:: SLURM options
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Description
   * - ``exclude``
     - Comma separated list of nodes to exclude. For ``posydon-popsyn check``
       this is also available as ``--exclude``.
   * - ``launcher``
     - Command prefix starting a task (default: ``srun``).


.. _scheduler_layer:

How the scheduler layer works
=============================

This section is for developers who change the job scripts of a tool or add
a scheduler. The code is in ``posydon/CLI/schedulers``.

Three classes work together:

- :class:`~posydon.CLI.schedulers.base.JobSpec` describes **what** a job
  needs and runs, independently of the scheduler: its name, resources
  (``nodes``, ``tasks_per_node``, ``cpus_per_task``, ``mem_per_cpu``,
  ``walltime``), accounting (``account``, ``queue``, ``email``,
  ``mail_type``), its log file (``output``) and its shell lines: ``setup``
  (e.g. exports), ``commands`` (run as they are) and ``launched_command``
  (started with the scheduler's task launcher, e.g. ``srun``).
- :class:`~posydon.CLI.schedulers.base.ArraySpec`, given as
  ``JobSpec.array``, makes the job an array of independent tasks: the
  ``command`` of each task, how many tasks there are (``n_tasks``, or
  ``task_ids`` to rerun only some of them), ``max_concurrent`` and a
  ``log_file`` per task.
- A :class:`~posydon.CLI.schedulers.base.Scheduler` backend, e.g.
  :class:`~posydon.CLI.schedulers.slurm.SlurmScheduler`, decides **how** this
  is expressed for one scheduler: the job script's directives and body, the
  submission line with dependencies, and the MPI launcher.

Commands and log file names can use placeholders, which each backend replaces
with its own mechanism:

.. list-table::
   :header-rows: 1
   :widths: 20 40 40

   * - Placeholder
     - Meaning
     - SLURM
   * - ``{task_id}``
     - index of the array task
     - ``$SLURM_ARRAY_TASK_ID`` (log files: ``%a``)
   * - ``{job_id}``
     - ID of the job
     - ``$SLURM_JOB_ID`` or ``$SLURM_ARRAY_JOB_ID`` (log files: ``%j``,
       ``%A``)
   * - ``{job_end}``
     - end of the job's walltime, in seconds since the epoch
     - ``$SLURM_JOB_END_TIME``

Format specs are allowed, e.g. ``{task_id:04d}``.

A tool gets a backend with :func:`~posydon.CLI.schedulers.get_scheduler`,
which checks the scheduler options against the backend's ``options``, and
writes a job script with ``Scheduler.write``:

.. code-block:: python

    from posydon.CLI.schedulers import ArraySpec, JobSpec, get_scheduler

    scheduler = get_scheduler('slurm', exclude='node01')
    job = JobSpec(
        name='example', walltime='02:00:00', mem_per_cpu='4G',
        account='my_account', queue='normal', cpus_per_task=1,
        setup=['export PATH_TO_POSYDON=/path/to/POSYDON'],
        array=ArraySpec(command='python run.py --index {task_id}',
                        n_tasks=10,
                        log_file='logs/example_{job_id}_{task_id}.out'))
    scheduler.write(job, scheduler.file_name('example'))   # example.slurm

    with open('submit.sh', 'w') as f:
        f.write(scheduler.submit_line('RUN_ID', 'example.slurm'))
        f.write(scheduler.submit_line('MERGE_ID', 'merge.slurm',
                                      after='RUN_ID'))

``example.slurm`` then reads

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=example
    #SBATCH --account=my_account
    #SBATCH --partition=normal
    #SBATCH --cpus-per-task=1
    #SBATCH --mem-per-cpu=4G
    #SBATCH --time=02:00:00
    #SBATCH --array=0-9
    #SBATCH --output=logs/example_%A_%a.out
    #SBATCH --exclude=node01

    export PATH_TO_POSYDON=/path/to/POSYDON
    srun python run.py --index $SLURM_ARRAY_TASK_ID

and ``submit.sh`` submits the second job only after the first one succeeded:

.. code-block:: bash

    RUN_ID=$(sbatch --parsable example.slurm)
    MERGE_ID=$(sbatch --parsable --dependency=afterok:${RUN_ID} --kill-on-invalid-dep=yes merge.slurm)

``Scheduler.render`` builds a script from ``#!/bin/bash``, the backend's
``directives(job)`` and its ``body(job)``; ``Scheduler.write`` saves it.
``submit_line(variable, script, after, condition)`` stores the new job's ID
in the bash variable ``variable``. ``after`` names the variables of the jobs
it waits for, and ``condition`` is ``'ok'`` (only if they succeeded) or
``'any'`` (after they ended in any way). ``mpi_launcher(n_ranks, ...)`` gives
the command prefix starting an MPI program inside a job, used for dynamic
MESA grids.

The tools build their jobs in these places:

- ``posydon-popsyn``: ``popsyn_array_job`` and ``popsyn_merge_job`` in
  ``posydon/CLI/io.py``, used by ``setup`` and by the rescue jobs of
  ``check``.
- ``posydon-setup-grid``: the grid job (an array job, or one MPI job for
  dynamic grids) and the cleanup job.
- ``posydon-setup-pipeline``: an array job (over the grids) per step, plot
  and check, and the cleanup jobs.


Adding a scheduler
------------------

1. Subclass :class:`~posydon.CLI.schedulers.base.Scheduler` in a new module
   of ``posydon/CLI/schedulers``.
2. Set ``name`` (used to select it, e.g. ``--scheduler <name>``),
   ``extension`` (of the job scripts), ``submit_program`` and ``options``, a
   dictionary mapping each option name to ``(type, default, help)``.
3. Implement ``directives``, ``body``, ``submit_line`` and ``mpi_launcher``.
   ``body`` replaces the placeholders and starts ``launched_command`` and
   (if ``ArraySpec.launched``) each array task with the scheduler's task
   launcher.
4. Add the class to ``SCHEDULERS`` in ``posydon/CLI/schedulers/__init__.py``.

All tools then accept the new scheduler name, and its options are read from
the same places as SLURM's.
