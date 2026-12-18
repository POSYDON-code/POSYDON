.. _supernova_models:

Supernova Models
================

POSYDON supports different supernova models for the formation of compact objects.
The supernova model is set in the ``[step_SN]`` section of the configuration file of the population synthesis model.

Overview
--------

The supernova treatment in POSYDON is determined by two key aspects:

1. **Core-collapse mechanism**: The physical prescription for computing remnant properties
2. **Computational approach**: How and when the collapse outcome is calculated

Core-Collapse Mechanisms
------------------------

POSYDON supports the following core-collapse mechanisms:

.. list-table:: Core-collapse mechanisms
   :header-rows: 1
   :widths: 20 10 70

   * - Mechanism
     - Engine
     - Description
   * - **Fryer+12-delayed**
     - ``None``
     - Delayed supernova engine of Fryer et al. (2012): the remnant mass follows from the CO core mass.
   * - **Fryer+12-rapid**
     - ``None``
     - Rapid supernova engine of Fryer et al. (2012): the remnant mass follows from the CO core mass.
   * - **Sukhbold+16-engine**
     - ``N20``, ``W20``, ``S19.8``, ``W15``, ``W18``
     - Pre-computed neutrino-driven explosions of Sukhbold et al. (2016).
       The model with the nearest He core mass decides whether the star explodes.
       If it does, the star leaves a NS, whose mass is interpolated between the models in He core mass.
       If it does not, the star forms a BH by direct collapse.
       Stars with He cores above the heaviest model (14.61 Msun) form BHs.
   * - **Patton&Sukhbold20-engine**
     - ``N20``, ``W20``, ``S19.8``, ``W15``, ``W18``, ``Ertl2020``
     - CO-core models of Patton & Sukhbold (2020).
       The CO core of the star at He depletion (its mass and carbon mass fraction) is mapped onto the nearest model.
       The criterion of Ertl et al. (2016), with the parameters of the chosen engine, judges the model's M4 and mu4.
       If the star explodes, it leaves a NS whose baryonic mass is M4.
       If it does not, it forms a BH by direct collapse.
       CO cores of 2.5 Msun or less explode, leaving a NS of 1.25 Msun (baryonic), and CO cores of 10 Msun or more form BHs.
   * - **Couch+20-engine**
     - ``"1.0"``, ``"1.2"``, ``"1.23"``, ``"1.25"``, ``"1.27"``, ``"1.3"``, ``"1.4"``
     - Turbulence-aided neutrino-driven explosions of Couch et al. (2020).
       The engine is the turbulence strength, given as a string.
       The model with the nearest He core mass decides between explosion and failed explosion (BH by direct collapse).
       Couch et al. give no remnant masses, so every NS gets a baryonic mass of 1.4 Msun.
       With turbulence strengths of 1.3 and 1.4 no model forms a BH.
       From 1.2 upwards, stars with He cores above the heaviest model (14.68 Msun) explode.
   * - **direct**
     - ``None``
     - The collapsing mass forms the remnant: the He core, or the whole star with ``conserve_hydrogen_envelope = True``.
   * - **direct_he_core**
     - ``None``
     - Deprecated and to be removed in a future release, with a ``DeprecationWarning``: the same as ``direct`` with ``conserve_hydrogen_envelope = False``.

``Maltsev+25-engine`` is not available in this version of POSYDON.
``Patton&Sukhbold20-engine`` with engine ``N20`` is used instead, with a warning.

..
  * - **Maltsev+25-engine**
    - ``M16``
    - Maltsev et al. (2025) with updated explodability criteria and neutrino-driven physics. **Only valid M_CO < 10 Msun!**


Neutron Star or Black Hole
^^^^^^^^^^^^^^^^^^^^^^^^^^

**Failed explosions.**
A failed explosion forms a BH by direct collapse of the collapsing mass: the He core, or the whole star with ``conserve_hydrogen_envelope = True``.
Stars above the pair-instability gap (see below) collapse directly into a BH, whatever the mechanism.

**Gravitational mass.**
The mechanism gives the baryonic mass of the remnant, :math:`m_\mathrm{bar}`.
Its gravitational mass follows Lattimer & Yahil (1989), with the mass lost to neutrinos capped at :math:`\Delta m_\nu =` ``max_neutrino_mass_loss`` (default 0.5 Msun):

.. math::

   m_\mathrm{grav} = \max\left[\frac{20}{3}\left(\sqrt{1 + 0.3\,m_\mathrm{bar}} - 1\right),\ m_\mathrm{bar} - \Delta m_\nu\right].

**NS or BH.**

- A remnant with :math:`m_\mathrm{grav}` at or above ``max_NS_mass`` (default 2.5 Msun) is a BH, and a lighter one is a NS.
- This holds in every computational approach, also when it overrides the explosion criterion of an engine. A ``ReplaceValueWarning`` then says so.
- For example, with ``Couch+20-engine`` and weak turbulence, failed explosions with a collapsing mass below 2.97 Msun give NSs with a fallback fraction of 1.


Pulsational pair-instability supernova prescriptions
----------------------------------------------------

POSYDON also supports prescriptions for pulsational pair-instability supernovae (PPISN) and pair-instability supernovae (PISN), which are set with the option ``PISN``:

.. list-table:: (P)PISN prescriptions
   :header-rows: 1
   :widths: 20 10 70

   * - Prescription
     - Parameters
     - Description
   * - **Marchant+19**
     - ``None``
     - He-core mass ranges of Marchant et al. (2019):
       PPISN candidates for 31.99–61.10 Msun, with the mass left after the pulses from the fit of Breivik et al. (2020);
       PISN (no remnant) for 61.10–124.12 Msun;
       direct collapse into a BH above.
   * - **Hendriks+23**
     - ``PISN_CO_shift``, ``PPI_extra_mass_loss`` and ``conserve_hydrogen_PPI``
     - Hendriks et al. (2023) prescription for PPISN and PISN mass loss.
       PPISN candidates have CO-core masses of 38–114 Msun, shifted by ``PISN_CO_shift``; stars above collapse directly into a BH.
       The pulses remove the mass of Eq. 6 of Hendriks et al. (2023) plus ``PPI_extra_mass_loss``.
       They remove it from the He core, or from the whole star with ``conserve_hydrogen_PPI = True``.
       PISN occurs if the remnant mass after the pulses is less than 10 Msun.
   * - a number
     - \-
     - Stars with a He core above this mass (Msun) are PPISN candidates, and their remnant mass is capped at it.
   * - ``None``
     - \-
     - No pair instability.

The default ``PPI_extra_mass_loss = -20.0`` Msun reduces the mass lost in the pulses, to reproduce the results of Farag et al. (2022).
The maximum BH mass then rises, while the PISN boundary stays at a He core mass of about 72 Msun (Andrews et al. 2025, Section 2.2.1 and Figure 1).
Hendriks et al. (2023) themselves only explored values from 0 to +20 Msun.

**Labels.**

- A PPISN candidate is labelled PPISN only if the mass left after the pulses is lower than the remnant mass of the core-collapse mechanism; its remnant mass is then capped at that value. Otherwise the star is labelled CCSN.
- A star that the pulses disrupt is labelled PISN and leaves no remnant.
- The labels therefore depend on the core-collapse mechanism and can differ from the mass ranges of the papers.



Computational Approaches
------------------------

The outcome of core collapse can be computed using three different approaches, controlled by configuration flags.
They are tried in this order:

1. **Interpolated values** (``use_interp_values``): used if the interpolated outcome is consistent with the star.
2. **Stellar profile** (``use_profiles``): used if the star has one.
3. **Core masses** (``use_core_masses``).

In the two computed approaches, the mechanism decides the explosion and the remnant mass. The profile is collapsed to get the mass, spin and disk of a BH, and the ejecta. Without a profile, the BH spin comes from the angular momentum of the star.

Pre-Trained Interpolators
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block::

   use_interp_values = True
   use_profiles = True
   use_core_masses = True

This is the **default and recommended approach** for population synthesis.
The pre-trained interpolators use outcomes that were computed offline from the detailed MESA stellar profiles.
Because the on-the-fly calculations use the down-sampled profiles, the interpolators are generally more accurate and faster.
The interpolators exist only for the pre-defined supernova models below, so the other options must match one of them (see `Configuration`_).
If the interpolated outcome does not fit the star, for example a different type of supernova, the outcome is computed instead.
For pair-instability candidates, interpolated PPISN and PISN outcomes are not used: the pulsations are always computed from the star's core masses.


On-the-Fly Calculations with Downsampled Profiles
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block::

   use_interp_values = False
   use_profiles = True
   use_core_masses = False

This approach recalculates the core-collapse outcome during the simulation using stellar profiles. However, unlike the detailed profiles used to train the interpolators, these profiles are **downsampled** (reduced resolution) for computational efficiency.

**Advantages**: More flexible, can handle evolutionary scenarios not covered by pre-computed grids, allows for model exploration

**Disadvantages**: Slower than interpolators, potential accuracy loss due to profile downsampling

**When to use**: For detailed model comparisons, sensitivity studies, or cases requiring custom physics

Core-Masses Approach (Classical Population Synthesis)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block::

   use_interp_values = False
   use_profiles = False
   use_core_masses = True

This classical approach uses only the core masses at carbon depletion, without requiring detailed stellar profiles.

Pre-Defined Supernova Models
----------------------------

POSYDON provides a set of pre-defined supernova models (``SN_MODEL_v2_XX``) for which
the initial-final interpolator has been trained.
This requires the user to correctly set the supernova mechanism and engine in the configuration file of the population synthesis model.

Model Overview
^^^^^^^^^^^^^^

The following table lists all pre-defined supernova models and their key characteristics:

.. list-table:: Pre-defined SN Models
   :header-rows: 1
   :widths: 12 25 8 18 18

   * - Model
     - Mechanism
     - Engine
     - Conserve H-env
     - PPI Mass Loss

   * - SN_MODEL_v2_01
     - Fryer+12-delayed
     - \-
     - No
     - -20.0

   * - SN_MODEL_v2_02
     - Fryer+12-delayed
     - \-
     - Yes
     - -20.0

   * - SN_MODEL_v2_03
     - Fryer+12-delayed
     - \-
     - No
     - 0.0

   * - SN_MODEL_v2_04
     - Fryer+12-delayed
     - \-
     - Yes
     - 0.0

   * - SN_MODEL_v2_05
     - Fryer+12-rapid
     - \-
     - No
     - -20.0

   * - SN_MODEL_v2_06
     - Fryer+12-rapid
     - \-
     - Yes
     - -20.0

   * - SN_MODEL_v2_07
     - Fryer+12-rapid
     - \-
     - No
     - 0.0

   * - SN_MODEL_v2_08
     - Fryer+12-rapid
     - \-
     - Yes
     - 0.0

   * - SN_MODEL_v2_09
     - Sukhbold+16-engine
     - N20
     - No
     - -20.0

   * - SN_MODEL_v2_10
     - Sukhbold+16-engine
     - N20
     - Yes
     - -20.0

   * - SN_MODEL_v2_11
     - Sukhbold+16-engine
     - N20
     - No
     - 0.0

   * - SN_MODEL_v2_12
     - Sukhbold+16-engine
     - N20
     - Yes
     - 0.0

   * - SN_MODEL_v2_13
     - Patton&Sukhbold20-engine
     - N20
     - No
     - -20.0

   * - SN_MODEL_v2_14
     - Patton&Sukhbold20-engine
     - N20
     - Yes
     - -20.0

   * - SN_MODEL_v2_15
     - Patton&Sukhbold20-engine
     - N20
     - No
     - 0.0

   * - SN_MODEL_v2_16
     - Patton&Sukhbold20-engine
     - N20
     - Yes
     - 0.0

   * - SN_MODEL_v2_17
     - Sukhbold+16-engine
     - W20
     - No
     - -20.0

   * - SN_MODEL_v2_18
     - Sukhbold+16-engine
     - W20
     - Yes
     - -20.0

   * - SN_MODEL_v2_19
     - Sukhbold+16-engine
     - W20
     - No
     - 0.0

   * - SN_MODEL_v2_20
     - Sukhbold+16-engine
     - W20
     - Yes
     - 0.0

   * - SN_MODEL_v2_21
     - Patton&Sukhbold20-engine
     - W20
     - No
     - -20.0

   * - SN_MODEL_v2_22
     - Patton&Sukhbold20-engine
     - W20
     - Yes
     - -20.0

   * - SN_MODEL_v2_23
     - Patton&Sukhbold20-engine
     - W20
     - No
     - 0.0

   * - SN_MODEL_v2_24
     - Patton&Sukhbold20-engine
     - W20
     - Yes
     - 0.0

..
  * - SN_MODEL_v2_25
    - Maltsev+25-engine
    - M16
    - No
    - -20.0
  * - SN_MODEL_v2_26
    - Maltsev+25-engine
    - M16
    - Yes
    - -20.0
  * - SN_MODEL_v2_27
    - Maltsev+25-engine
    - M16
    - No
    - 0.0
  * - SN_MODEL_v2_28
    - Maltsev+25-engine
    - M16
    - Yes
    - 0.0

All pre-defined models use:

- ``use_interp_values = False`` (on-the-fly calculations, not pre-trained interpolators)
- ``use_profiles = True`` (detailed MESA profiles, downsampled during calculation)
- ``use_core_masses = False``

Configuration
^^^^^^^^^^^^^

The supernova options are set in the ``[step_SN]`` section of the configuration file of the population synthesis model.
To use the interpolators of a pre-defined model, set that model's options.
For example, for ``SN_MODEL_v2_13``:

.. code-block:: ini

   [step_SN]
     mechanism = 'Patton&Sukhbold20-engine'
     engine = 'N20'
     PISN = 'Hendriks+23'
     PISN_CO_shift = 0.0
     PPI_extra_mass_loss = -20.0
     conserve_hydrogen_envelope = False
     use_interp_values = True
     use_profiles = True
     use_core_masses = True

With ``use_interp_values = True``, every option of the pre-defined models except ``ECSN`` and the ``use_*`` options must match one of them, otherwise ``StepSN`` raises an error when it is created.
These options are listed in ``DEFAULT_SN_MODEL`` in ``posydon/grids/SN_MODELS.py``, for example ``max_NS_mass``, ``max_neutrino_mass_loss`` and ``allow_spin_None``.
With ``use_interp_values = False``, any combination of the options can be used.
