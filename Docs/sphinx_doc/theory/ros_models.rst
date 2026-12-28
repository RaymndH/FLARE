
.. role:: cpp(code)
   :language: c++

.. _sec:ROS_Models:

Rate-of-Spread Models
=====================

Overview
--------

FLARE provides seven rate-of-spread models and a per-cell hybrid of two of them, selected with the :cpp:`erf.fire.ros_model` parameter: Rothermel (1972, the default), the BEHAVE multi-class Rothermel, MacArthur (1966), Cheney-Gould (1998), its earlier ``grass_simple`` fit, the Canadian FBP system and Balbi (2009 or 2020), plus a prescribed field. All consume the same effective midflame wind and write to the same ``fire_ros`` MultiFab, so the propagation methods in :ref:`sec:FirePropagation` are independent of the choice.

Sub-phase A adds per-fuel wind extraction height following WRF-SFIRE :cpp:`fcwh` convention. This is controlled by the :cpp:`erf.fire.use_per_fuel_wind_ht` parameter and is backward-compatible with the global wind reference height approach.

The wind can also be sampled above the flames and brought down to the target height, the second interpolation option of the Community Fire Behavior Model (Jiménez y Muñoz et al., 2026), meant to drive the fire with an ambient wind rather than one already accelerated by its own plume. With :cpp:`erf.fire.wind_sample_ht` :math:`= z_s > 0` every atmospheric column is sampled at :math:`z_s` above its own ground and the result is scaled with a neutral log profile of roughness :cpp:`erf.fire.wind_sample_z0` :math:`= z_0` (each column's surface-layer :math:`z_0` with :cpp:`erf.fire.wind_sample_z0_source = "surface_layer"`),

.. math::

   U(z_{ref}) = U(z_s)\, \frac{\ln(z_{ref}/z_0)}{\ln(z_s/z_0)},

where :math:`z_{ref}` is :cpp:`erf.fire.wind_ref_ht` or the per-fuel height. The default, 0, samples at the target height as before. The regression test ``Exec/RegTests/FireWindSampling`` checks the factor against a run that samples at :math:`z_s` directly.

Rothermel (1972) - Default
---------------------------

The default single-class empirical model implemented in Phases 1-12. This model computes the rate of fire spread based on fuel characteristics, moisture content, wind speed, and slope.

**Key parameter:** :cpp:`ros_model = "rothermel"`

**Reaction-velocity exponent.** The optimum reaction velocity is
:math:`\Gamma' = \Gamma'_{max} (\beta/\beta_{op})^A \exp[A(1-\beta/\beta_{op})]`.
Two published forms of the exponent :math:`A` exist, with :math:`\sigma` the
fuel-bed surface-area-to-volume ratio in ft\ :sup:`-1`:

.. math::

   A_\mathrm{Albini} = 133\,\sigma^{-0.7913}, \qquad
   A_\mathrm{Rothermel} = \frac{1}{4.774\,\sigma^{0.1} - 7.27}.

The first is Albini's (1976) revision and the default; the second is
Rothermel's (1972) Eq. 39, which WRF-Fire uses. :cpp:`erf.fire.reaction_velocity_formula = "rothermel"`
selects it. The two cross near :math:`\sigma = 1800` ft\ :sup:`-1`; for
Anderson's short grass (:math:`\sigma = 3500`) :math:`A` is 0.209 and 0.284,
and the no-wind rate of the Anderson models changes by -8.3 % (FM9) to +3.5 %
(FM13), whatever the moisture (the moisture terms are common to both forms). :math:`A_\mathrm{Rothermel}` has a pole at
:math:`\sigma = (7.27/4.774)^{10} = 67.1`; the code clamps :math:`\sigma` to at
least 100, above it. Only :math:`A` changes.

**WRF-Fire net fuel load.** Rothermel's net load is :math:`w_n = w_0 (1 - S_T)`;
WRF-Fire computes :math:`w_n = w_0 / (1 + S_T)`. :cpp:`erf.fire.wrf_net_fuel_load_formula = "wrf"`
selects WRF-Fire's form (default ``"rothermel"``). With :math:`S_T = 0.0555`
the two differ by :math:`1/(1 - S_T^2) = 1.0031`, and :math:`I_R` and
:math:`R_0` scale by that factor; the packing ratio and bulk density keep
:math:`w_0`.

**WRF-Fire fuel load.** WRF-Fire takes its fuel load as wet mass and removes the
water before Rothermel, :math:`w_0 \to (1 - b)\,w_0` with :math:`b = M/(1+M)`.
:cpp:`erf.fire.wrf_bmst_compat = true` applies the same deflation, with
:math:`M` the dead-load-weighted dead moisture, before the packing ratio, bulk
density, net load, reaction intensity and propagating flux ratio are formed.
The slope factor, :math:`5.275\,\beta^{-0.3}`, takes the deflated packing ratio
too, as in WRF-Fire. ERF's fuel tables are oven-dry already, so this is a
comparison option, not a correction. It does not make ERF reproduce WRF-Fire:

- ERF takes the 1-h SAV as the bed SAV; WRF-Fire a per-category value.
- ERF uses :math:`w_0(1-S_T)` for the net load unless
  :cpp:`erf.fire.wrf_net_fuel_load_formula = "wrf"`; WRF-Fire :math:`w_0/(1+S_T)`.
- ERF's :math:`M` is the dead moisture only, while it deflates the whole load,
  live included; WRF-Fire's moisture average includes live fuel where there is
  some (Anderson 2, 4, 5, 7, 10 and the GR, GS, SH and TU fuels).
- ERF keeps its own heat contents and its wind limit
  (:cpp:`erf.fire.use_wind_limit`, by default Rothermel's
  :math:`U \le 0.9\,I_R`, which both options move through :math:`I_R`);
  WRF-Fire caps the rate itself at 6 m/s.
- The fuel consumed and the heat released still use the full dry load.

A lower load changes the no-wind rate either way: it is slower for short grass
(FM1) and faster for FM8, 9, 12 and 13. It also raises the wind factor through
:math:`(\beta/\beta_{op})^{-E}`, so for FM1 at 4 m/s with the wind limit off
the two nearly cancel (+0.006 % in the head rate). Under the default wind
limit :math:`U \le 0.9\,I_R` the lower :math:`I_R` also lowers the limit,
which binds at that wind: the head rate drops 12.8 % (1.509 to 1.316 m/s; 0.09 %
under the fuel-class cap).

All three options act wherever the Rothermel coefficients are built: the uniform
fuel, the per-fuel table of a fuel map (deck-defined fuels included) and the
rebuild with :cpp:`erf.fire.moisture_dynamic`; that covers a hybrid with a
Rothermel member. BEHAVE keeps its own Albini form, and the other models ignore
the three keys with a warning. ``Exec/RegTests/FireReactionVelocityFormula`` checks
the head rate of each combination, and of :cpp:`wrf_net_fuel_load_formula = "wrf"`
on the uniform-fuel, fuel-map and per-cell paths.

**References:**

- Rothermel, R.C. (1972). A Mathematical Model for Predicting Fire Spread in Wildland Fuels. USDA Forest Service Research Paper INT-115.
- Albini, F.A. (1976). Estimating wildfire behavior and effects. USDA Forest Service General Technical Report INT-30.

**Per-cell moisture.** With :cpp:`erf.fire.moisture_dynamic` the dead
moistures differ between cells, and with
:cpp:`erf.fire.rothermel_cell_moisture = true` (the default since October
2026) the Rothermel coefficients are built once per fire step in every cell
from that cell's own 1-h, 10-h and 100-h moistures (clamped to [0.01, 0.40]
as the domain means are) into a coefficient field that the isotropic and
directional kernels read; the cell's fuel enters that field only with
:cpp:`rothermel_per_fuel`, so a fuel map without it keeps the uniform fuel
as before. ``false`` restores the earlier form, every cell on the
coefficients of the domain-mean moistures, which a wet valley or a dry ridge
could not change. Every coupled Rothermel run moves with this default
(``ERF_GTestRothermelCellMoisture``).

**Wind limit.** Rothermel (1972, eq. 87) bounds the wind factor by the
condition :math:`U \le 0.9\, I_R` (:math:`U` in ft/min, :math:`I_R` the
reaction intensity in BTU/ft²/min), beyond which the rate was not fitted;
:cpp:`erf.fire.use_wind_limit` (default true) applies it to the Rothermel
and BEHAVE kernels, on every path. For Anderson model 1 at 8 % moisture
:math:`I_R` is about 765 BTU/ft²/min, so the limit is about 690 ft/min
(3.5 m/s midflame), and at a 2.2 m/s midflame wind (a 6 m/s reference wind)
the head rate is 0.43 m/s against 0.22 m/s under the fuel-class rule.
That rule, 300 ft/min for fuels with a surface-area-to-volume ratio above
1000 ft⁻¹ and 500 ft/min otherwise, is not a published rule; it was this
code's default until October 2026 and it is kept as :cpp:`erf.fire.wind_limit =
"fuel_class"`. ``ERF_GTestWindLimit`` checks both.

MacArthur (1966) Australian Formula
------------------------------------

**Key parameter:** :cpp:`ros_model = "macarthur"`

This model implements the MacArthur (1966) Mark 5 Forest Fire Danger Meter formula used in WRF-SFIRE as ``ibeh=0`` (Clark et al. 2004).

.. math::

   R = R_b \cdot \exp(0.8424 \cdot \max(U,\,0))

where :math:`R_b = 0.18\ \text{m/s}` is the backing (no-wind) rate of spread and :math:`U` is the effective midflame wind speed [m/s]. The exponential is capped at :cpp:`erf.fire.macarthur.ros_max` (default 6 m/s, WRF-Fire's cap; it would reach 12 m/s at a 5 m/s midflame wind); 0 removes the cap. The wind is bounded where the rate reaches the cap before the exponential is taken, and the exponent at 40 in every case (a rate of 4e16 m/s, finite with its square in single precision), so no wind and no cap overflows it; uncapped, the rate is finite there but not physical.

The model is appropriate for Australian grassland and open forest fuels. It is not calibrated for North American FBFM13 fuel models.

**References:**

- McArthur, A.G. (1966). Weather and Grassland Fire Behaviour. Leaflet 100, Forestry and Timber Bureau, Canberra.
- Clark, T.L., Coen, J.L. &amp; Latham, D. (2004). Description of a coupled atmosphere-fire model. *International Journal of Wildland Fire*, 13, 49-63.

Balbi (2009) Physical Model
----------------------------

**Key parameter:** :cpp:`ros_model = "balbi"`

This is a physics-based model derived from the radiant energy flux received by unburned fuel from a tilted flame front. It computes rate of spread as a function of wind, slope, fuel properties and fuel moisture.

.. math::

   R = A \cdot (1 + \sin\alpha - \cos\alpha)

   A = \frac{\chi \, \sigma_m \, \delta_m}{2 \, \tau_0 \, B^*}

   \chi = \frac{r_{00} \sigma_m}{1 + r_{00} \sigma_m}

   B^* = \frac{C_{pf} (T_i - T_a) + M_f \Lambda}{h}

   \tan\alpha = \frac{U}{v_b} + \tan\theta

   v_b = \sqrt{\frac{g \cdot \delta_m \cdot (T_f - T_a)}{T_a}}

where :math:`A` [m/s] is the amplitude coefficient, :math:`\chi` [-] is the fraction of combustion heat radiated forward, :math:`B^*` [-] is the dimensionless energy needed to ignite the fuel, :math:`v_b` [m/s] is the buoyancy velocity, :math:`U` [m/s] is the effective midflame wind speed, :math:`\theta` [radians] is the terrain slope, :math:`\sigma_m` [1/m] is the surface-area-to-volume ratio of the 1-hr dead fuel, :math:`\delta_m` [m] is the fuel bed depth, :math:`h` [J/kg] is the heat of combustion, :math:`M_f` [-] is the fuel moisture content, :math:`\Lambda` [J/kg] is the latent heat of vaporisation, :math:`g` is gravitational acceleration, :math:`T_f` is flame temperature, :math:`T_i` is ignition temperature and :math:`T_a` is ambient temperature.

Fuel properties enter :math:`A` through :math:`\sigma_m`, :math:`\delta_m` and :math:`h`, so ROS varies by fuel model. When a spatial fuel map is loaded, per-cell coefficients are taken from a lookup table built for the 13 Anderson fuel models; fuel code 0 (non-burnable) gives zero spread. When :cpp:`erf.fire.moisture_dynamic = true`, :math:`B^*` and hence :math:`A` are rebuilt each step from the domain-average 1-hr moisture.

The model returns zero ROS when fuel bed depth :math:`\delta_m < 0.01` m.

Cells whose wind exceeds 25 m/s, or holds a non-finite value, fall back to the domain-mean wind before the ROS is evaluated.

Balbi (2020) convective-radiative form
``````````````````````````````````````

Setting :cpp:`erf.fire.balbi.formulation = "2020"` selects the convective-radiative model of Balbi et al. (2020) instead. The rate of spread is the root of

.. math::

   R = R_b + R_c + R_r

   R_b = \min\!\left(\frac{S}{\pi}, 1\right) \frac{B T^4}{\beta \rho_v q}

   R_c = \frac{s \Delta H}{q \tau_0} \min\!\left(\delta_m, \frac{2\pi}{s\beta}\right)
         \left[ \frac{\delta_m}{2\delta_m + H}\tan\alpha + \frac{U e^{-K_1 \sqrt{\beta} R}}{u_0} \right]

   R_r = A R \frac{1 + \sin\gamma - \cos\gamma}{1 + R\cos\gamma/(s r_{00})}

with the ignition energy, radiant factor, radiant fraction, flame temperature, vertical gas velocity, flame tilt and flame height

.. math::

   q = C_{pf}(T_i - T_a) + M_f\left(\Lambda + C_{pw}(T_{vap} - T_a)\right)

   A = \min\!\left(\frac{S}{2\pi}, 1\right)\frac{\chi_0 \Delta H}{4q}
   \qquad
   \chi = \frac{\chi_0}{1 + R\cos\gamma/(s r_{00})}

   T = T_a + \frac{\Delta H (1 - \chi)}{C_{pa}(s_t + 1)}
   \qquad
   u_0 = \frac{2(s_t+1)}{\tau_0}\frac{T}{T_a}\frac{\rho_v}{\rho_a}\min(S, 2\pi)

   \gamma = \arctan\left(\tan\alpha + \frac{U}{u_0}\right)
   \qquad
   H = \frac{u_0^2}{g\left(T/T_a - 1\right)}

where :math:`\beta = w/(\delta_m \rho_v)` is the packing ratio, :math:`S = s \beta \delta_m` is twice the leaf area index, :math:`w` is the 1-hr dead fuel load, :math:`\rho_v` the fuel particle density, :math:`B` the Stefan-Boltzmann constant, :math:`K_1` a drag coefficient and :math:`s_t` the air-to-pyrolysis-gas mass ratio.

Two properties distinguish it from the 2009 form: the radiative base term :math:`R_b` gives a nonzero rate of spread with no wind and no slope, and the wind response does not saturate.

The equation is solved per cell by bisection on :math:`f(R) = R_b + R_c + R_r - R`. The reference implementations iterate by plain substitution, which oscillates rather than converging when the radiative coefficient :math:`A` is well below one — the low-fuel-load case of Fig. 3 in the paper. Since :math:`R_c` decays with :math:`R` and :math:`R_r` saturates, :math:`f` is positive at :math:`R = 0` and negative at the 30 m/s cap, so a bracketed solve always returns a root in a fixed number of steps. :cpp:`erf.fire.balbi.max_iter` and :cpp:`erf.fire.balbi.tol` control it.

Note that :cpp:`erf.fire.balbi.r_00` defaults to :math:`2.5\times10^{-5}` under this formulation, the value fitted by Balbi et al. (2020), rather than the :math:`2.5\times10^{-4}` m radiation length scale of the 2009 form. Setting it explicitly overrides the formulation-dependent default.

Optional couplings
``````````````````

Three couplings apply to both formulations and are off by default.

:cpp:`erf.fire.balbi.directional = true` evaluates the ROS along the local front normal :math:`\hat{n} = \nabla\phi/|\nabla\phi|` rather than from the wind and slope magnitudes:

.. math::

   \tan\gamma = \frac{\mathbf{U}\cdot\hat{n}}{v_b} + \nabla z \cdot \hat{n}

The ROS field is rebuilt inside every Runge-Kutta stage, so head, flank and backing spread come from the model rather than from an imposed ellipse. This affects the level-set path only (:cpp:`erf.fire.propagation_method = "levelset"`); the FARSITE path takes its directionality from the ellipse. Under the 2009 form the backing ROS is exactly zero because that form has no base spread, so the pairing is most useful with the 2020 form. :cpp:`fire_ros` continues to hold the isotropic head-fire ROS and sets the level-set CFL.

:cpp:`erf.fire.balbi.use_surface_temp = true` takes the ambient temperature per cell from ``fire_surface_temp`` instead of the fixed :cpp:`erf.fire.balbi.T_a`. The coefficients are then rebuilt inside the kernel, since the ambient temperature enters the ignition energy, the flame temperature and the buoyancy velocity.

:cpp:`erf.fire.balbi.heat_flux_coupling = true` augments the vertical velocity scale with the fire-induced component

.. math::

   v_{b,Q} = k_{up}\sqrt{\frac{g Q H_{ref}}{\rho_a C_{pa} T_a}},
   \qquad
   v_{b,eff} = \sqrt{v_b^2 + v_{b,Q}^2}

applied to :math:`v_b` in the 2009 form and to :math:`u_0` in the 2020 form. A stronger plume stands the flame more upright and therefore reduces the forward spread. ``fire_heat_flux`` is filled at the end of the fire step, so this feedback lags the ROS by one fire step.

:cpp:`erf.fire.balbi.flame_temp_from_combustion = true` derives the 2009 mean flame temperature from the combustion energy, :math:`T_f = T_a + \Delta H (1 - \chi_0)/(C_{pa}(s_t+1))`, instead of the fixed :cpp:`erf.fire.balbi.T_f`. The 2020 form always computes its own flame temperature.

:cpp:`erf.fire.balbi.use_cell_moisture = true` takes the 1-hr dead fuel moisture per cell from the Phase 4 moisture ODE state (``fire_fuel_mc`` component 0) rather than the domain average, clamped to [0.01, 0.40] the same way the average is. It requires :cpp:`erf.fire.moisture_dynamic = true`, since that field does not evolve otherwise, and shares the in-kernel coefficient rebuild with :cpp:`use_surface_temp`.

:cpp:`erf.fire.balbi.use_moisture_extinction = true` zeroes the rate of spread once the fuel moisture reaches the fuel model's moisture of extinction :math:`M_x`. Neither Balbi formulation carries an extinction limit of its own, so without this a fuel bed wetter than its published :math:`M_x` still spreads. The cutoff is applied where the coefficients are built, so it covers the uniform, per-fuel-table and per-cell paths alike.

:cpp:`erf.fire.balbi.herb_curing` is the fraction of the live herbaceous load carried as cured dead fine fuel, which enters the 2020 packing ratio through :math:`w = w_{d1} + \text{curing} \cdot w_{lh}`. Only the 2020 form uses a fuel load — the 2009 amplitude coefficient depends on SAV, bed depth and heat content but not on loading — so this has no effect under the 2009 formulation.

Wind source
```````````

:cpp:`erf.fire.balbi.wind_source` selects which wind field the model consumes:

- ``"midflame"`` (default) is ``fire_wind_eff``, the wind after the Wind Adjustment Factor and the terrain corrections, which is what every other ROS model in ERF consumes.
- ``"reference"`` is ``fire_wind_ref``, the wind at :cpp:`erf.fire.wind_ref_ht` before either correction.

The distinction matters because the WAF is a Rothermel construct: it reduces the reference wind to a midflame value because Rothermel's :math:`\phi_w` is calibrated against midflame wind. Balbi instead normalises the wind by its own vertical velocity scale — :math:`v_b` in the 2009 form, :math:`u_0` in 2020 — which already encodes the flame's response to the flow. Applying the WAF first is therefore arguably a double reduction. The default keeps the existing behaviour; ``"reference"`` bypasses the terrain wind correction as well, since that is applied downstream of the WAF.

**Balbi model parameters:**

.. list-table::
   :widths: 30 15 15 40
   :header-rows: 1

   * - ParmParse Key
     - Default Value
     - Units
     - Description
   * - :cpp:`erf.fire.balbi.T_a`
     - 300.0
     - K
     - Ambient temperature
   * - :cpp:`erf.fire.balbi.T_f`
     - 1000.0
     - K
     - Mean flame temperature
   * - :cpp:`erf.fire.balbi.T_i`
     - 600.0
     - K
     - Ignition temperature
   * - :cpp:`erf.fire.balbi.delta_H`
     - 2.26e6
     - J/kg
     - Latent heat of vaporisation
   * - :cpp:`erf.fire.balbi.C_pf`
     - 1800.0
     - J/(kg·K)
     - Specific heat of dry fuel
   * - :cpp:`erf.fire.balbi.r_00`
     - 2.5e-4
     - m
     - Radiation length scale
   * - :cpp:`erf.fire.balbi.tau_0`
     - 75591.0
     - s/m
     - Residence time coefficient
   * - :cpp:`erf.fire.balbi.formulation`
     - "2009"
     - -
     - Formulation: "2009" or "2020"
   * - :cpp:`erf.fire.balbi.chi_0`
     - 0.3
     - -
     - Radiant fraction (2020)
   * - :cpp:`erf.fire.balbi.C_pa`
     - 1150.0
     - J/(kg·K)
     - Specific heat of air (2020)
   * - :cpp:`erf.fire.balbi.C_pw`
     - 4180.0
     - J/(kg·K)
     - Specific heat of water (2020)
   * - :cpp:`erf.fire.balbi.T_vap`
     - 373.0
     - K
     - Water vaporisation temperature (2020)
   * - :cpp:`erf.fire.balbi.K1`
     - 130.0
     - s/m
     - Drag coefficient (2020)
   * - :cpp:`erf.fire.balbi.st`
     - 17.0
     - -
     - Air-to-pyrolysis-gas mass ratio (2020)
   * - :cpp:`erf.fire.balbi.rho_a`
     - 1.2
     - kg/m³
     - Air density (2020)
   * - :cpp:`erf.fire.balbi.sigma_B`
     - 5.670374e-8
     - W/(m²·K⁴)
     - Stefan-Boltzmann constant (2020)
   * - :cpp:`erf.fire.balbi.max_iter`
     - 40
     - -
     - Root-solve iteration cap (2020)
   * - :cpp:`erf.fire.balbi.tol`
     - 1.0e-4
     - m/s
     - Root-solve bracket width (2020)
   * - :cpp:`erf.fire.balbi.directional`
     - false
     - -
     - Direction-dependent ROS on the level-set path
   * - :cpp:`erf.fire.balbi.use_surface_temp`
     - false
     - -
     - Per-cell ambient temperature from fire_surface_temp
   * - :cpp:`erf.fire.balbi.flame_temp_from_combustion`
     - false
     - -
     - Derive T_f from the combustion energy (2009)
   * - :cpp:`erf.fire.balbi.use_cell_moisture`
     - false
     - -
     - Per-cell fuel moisture from the moisture ODE state
   * - :cpp:`erf.fire.balbi.use_moisture_extinction`
     - false
     - -
     - Zero the ROS at the moisture of extinction
   * - :cpp:`erf.fire.balbi.herb_curing`
     - 0.0
     - -
     - Cured fraction of the live herbaceous load (2020)
   * - :cpp:`erf.fire.balbi.wind_source`
     - "midflame"
     - -
     - Wind consumed: "midflame" or "reference"; needs the Balbi rate
       (ros_model or a hybrid member)
   * - :cpp:`erf.fire.balbi.heat_flux_coupling`
     - false
     - -
     - Augment the buoyancy velocity with the surface heat flux
   * - :cpp:`erf.fire.balbi.k_upward`
     - 1.0
     - -
     - Scale on the heat-flux induced velocity
   * - :cpp:`erf.fire.balbi.hf_ref_height`
     - 10.0
     - m
     - Reference height for the induced velocity

**Reference:**

- Balbi, J.-H., Rossi, J.-L., Marcelli, T. &amp; Santoni, P.-A. (2009). A physical model for wildland fires. *Combustion and Flame*, 156(12), 2217-2230.

- Balbi, J.-H., Chatelon, F.-J., Morvan, D., Rossi, J.-L., Marcelli, T. &amp; Morandini, F. (2020). A convective-radiative propagation model for wildland fires. *International Journal of Wildland Fire*, 29(8), 723-738.

Cheney-Gould (1998) Grassland Model
------------------------------------

**Key parameter:** :cpp:`ros_model = "cheney_gould"`

The grassland model of Cheney, Gould and Catchpole (1998), fitted to the
CSIRO Annaburroo experiments. The head rate in km/h for natural (undisturbed)
pasture is their eqs. 2 and 3,

.. math::

   R = (0.054 + 0.269\, U_{10})\, \phi_M\, \phi_C \qquad (U_{10} < 5),

   R = \bigl(1.4 + 0.838\,(U_{10} - 5)^{0.844}\bigr)\, \phi_M\, \phi_C \qquad (U_{10} \ge 5),

with :math:`U_{10}` the 10 m open wind in km/h; grazed pasture
(:cpp:`erf.fire.cheney_gould.pasture = "grazed"`) takes 0.209, 1.1 and 0.715
in place of 0.269, 1.4 and 0.838 (eqs. 4 and 5). The moisture coefficient is
piecewise in the dead fine fuel moisture :math:`M` [%],

.. math::

   \phi_M = e^{-0.108 M} \ (M < 12), \qquad
   \phi_M = 0.684 - 0.0342 M \ (12 \le M < 20,\ U_{10} < 10), \qquad
   \phi_M = 0.547 - 0.0228 M \ (12 \le M < 20,\ U_{10} \ge 10),

floored at zero, and the curing coefficient of the degree of curing
:math:`C` [%] is Cruz et al. (2015),
:math:`\phi_C = 1.036 / (1 + 103.989\, e^{-0.0996 (C - 20)})`
(:cpp:`erf.fire.cheney_gould.curing_curve = "cruz2015"`, default), or the
1998 paper's :math:`\phi_C = 1.12 / (1 + 59.2\, e^{-0.124 (C - 50)})`
(``"cheney1998"``). The model reads the reference wind of
:cpp:`erf.fire.wind_ref_ht` brought to 10 m with the neutral log profile of
:cpp:`erf.fire.wind_sample_z0` (until November 2026 it read the 6.1 m wind as
its 10 m wind, 11 % low over :math:`z_0 = 0.1` m);
:cpp:`erf.fire.cheney_gould.wind_source = "midflame"` hands it the
WAF-reduced midflame wind instead. A backing (negative) wind component is
treated as calm. At 20 km/h, 6 % moisture and full curing the model gives
1.40 m/s (5.0 km/h); in calm it gives 0.008 m/s.

The kernel takes :math:`M` and the curing from :cpp:`erf.fire.cheney_gould.moisture` and :cpp:`erf.fire.cheney_gould.curing`, or, with :cpp:`erf.fire.moisture_dynamic = true`, the domain-average 1-h moisture, on both the isotropic and the directional path. Per-cell moisture is not passed into the kernel.

Until October 2026 the name ``cheney_gould`` selected a different formula,
:math:`R = R_b\,(1 + 0.15\, U\,(c + 0.2))\, 20 / (M + 1)` with
:math:`R_b = 0.08\, c\, e^{-0.01 M}` m/s on the midflame wind
:math:`U` [m/s] and the curing :math:`c` in [0, 1], which is not from the
paper: it runs about 26x the 1998 model in calm and under a third of it at
20 km/h.
It is kept, unchanged, as :cpp:`ros_model = "grass_simple"` for reproducing
earlier results; ``ERF_GTestCheneyGould`` checks both against the equations
written out independently.

**Not appropriate for forest or shrub fuels (FM4-FM13).**

**Cheney-Gould model parameters:**

.. list-table::
   :widths: 30 15 15 40
   :header-rows: 1

   * - ParmParse Key
     - Default Value
     - Units
     - Description
   * - :cpp:`erf.fire.cheney_gould.moisture`
     - 10.0
     - %
     - Dead fine fuel moisture content
   * - :cpp:`erf.fire.cheney_gould.curing`
     - 1.0
     - [0-1]
     - Degree of curing (1 = fully cured)
   * - :cpp:`erf.fire.cheney_gould.pasture`
     - "natural"
     - -
     - "natural" or "grazed" pasture coefficients
   * - :cpp:`erf.fire.cheney_gould.curing_curve`
     - "cruz2015"
     - -
     - Curing coefficient: "cruz2015" or "cheney1998"
   * - :cpp:`erf.fire.cheney_gould.wind_source`
     - "reference"
     - -
     - "reference" (the wind at wind_ref_ht brought to 10 m, the model's U10) or "midflame"

**References:**

- Cheney, N.P., Gould, J.S. &amp; Catchpole, W.R. (1998). Prediction of fire spread in grasslands. *International Journal of Wildland Fire*, 8(1), 1-13.
- Cruz, M.G., Gould, J.S., Kidnie, S., Bessell, R., Nichols, D. &amp; Slijepcevic, A. (2015). Effects of curing on grassfires: II. Effect of grass senescence on the rate of fire spread. *International Journal of Wildland Fire*, 24(6), 838-848.

.. _sec:ROS_Behave:

BEHAVE Multi-Class Rothermel
----------------------------

**Key parameter:** :cpp:`ros_model = "behave"`

The multi-class form of Rothermel's model (Andrews, 2018) carries the dead
1-h, 10-h and 100-h classes, the live herbaceous and live woody classes, and a
dead herbaceous class that receives cured live herbaceous fuel, with separate
dead and live moisture damping and a live moisture of extinction from the
ratio of dead to live load (``ERF_BehaveModel.H``):
:math:`W' = \sum_\mathrm{dead} w\, e^{-138/\sigma} / \sum_\mathrm{live} w\, e^{-500/\sigma}`
and :math:`M_{x,\mathrm{live}} = 2.9\, W' (1 - M'_f / M_{x,\mathrm{dead}}) - 0.226`
(Rothermel 1972, Eq. 88; the live sum used :math:`e^{-138/\sigma}` before
October 2026, which lowered :math:`W'` by about 25 % and damped live fuel
too strongly). Both sums run over the size classes, each with its own SAV,
and the fine dead moisture :math:`M'_f` is weighted by the same
:math:`w\, e^{-138/\sigma}` per class. The fuel-bed SAV of the reaction
velocity, the packing ratio and the wind and slope factors is the
characteristic SAV :math:`\sigma = \sum_i f_i \sigma_i` over the dead and
live categories, :math:`f_i` the category area shares (Andrews 2018,
Eq. 72), as BehavePlus uses. Until November 2026 FLARE used the dead
category's SAV there and the category-mean SAVs in :math:`W'` and
:math:`M'_f`. The change moves fuels with a live load both ways. At 3/4/5 %
dead and 60 % live moisture in a 6.5 m/s midflame wind, fuels with a fine
live load and a coarser dead load spread faster: Scott-Burgan SH5 at
1.76 m/s against 0.65 m/s (characteristic SAV 1252 against 700 ft⁻¹), SH7
and SH8 about 3 times faster. Shrub and timber-understory fuels with a
coarse dead load spread slower, because the 10-h load no longer counts at
the fine category-mean SAV in :math:`W'`: SH3 at 0.30 and SH1 at 0.43 of
the old rate, TU1, TU5, SH2 and SH4 at 0.76-0.80. Grass fuels change by
about 1 % (GR2 0.960 to 0.949 m/s), and fuels with dead loads only are unchanged to rounding
(``ERF_GTestBehaveFuelMap``). The characteristic SAV and the per-class
sums are used under both :cpp:`erf.fire.behave.net_load` forms; there is no
option for the earlier form. The net load of each category is
Rothermel's surface-area-weighted load (eq. 53) with Albini's (1976) size
classes (Andrews 2018, eq. 61): :math:`w_n = \sum_j g_j\, w_{n,j}` with
:math:`g_j` the surface-area fraction summed over the classes of the same
size class (boundaries 1200, 192, 96, 48 and 16 ft⁻¹), so a cured
herbaceous load adds to the 1-h class while the 10-h and 100-h loads enter by
their area share, and the heat sink is Rothermel's eqs. 55-57,
:math:`\rho_b \sum_i f_i \sum_j f_{ij}\, \varepsilon_{ij}\, Q_{ig,ij}`,
with each class's own :math:`\varepsilon = e^{-138/\sigma}` and
:math:`Q_{ig} = 250 + 1116 M`. Until October 2026 the net load was the plain
sum of the classes and the sink used one :math:`\varepsilon` of the dead
SAV and the load-weighted moisture, which overstated the reaction intensity
of multi-class fuels by the inverse of the 1-h area share, 3.3x for FM10 and
5.2x for FM13 (the zero-wind rate 3.0x and 4.3x, the heat sink changing with
it); that net load and sink are kept as
:cpp:`erf.fire.behave.net_load = "sum"` (``ERF_GTestBehaveNetLoad``), with
the characteristic SAV above. With
:cpp:`erf.fire.moisture_dynamic = true` the state is rebuilt in every fire
cell from that cell's moistures, and the directional level-set path reads a
state rebuilt each step from the domain-average moistures; otherwise it is
computed once from the deck's. How the live moistures evolve is set by
:cpp:`erf.fire.moisture_live_model` (see the fuel moisture section).

**Per-fuel state on a fuel map.** With :cpp:`erf.fire.rothermel_per_fuel =
true` and a spatial fuel map, BEHAVE builds one state per fuel table slot,
from that slot's untransferred parameters at the current moistures (code 0
and zero-load slots give zero spread). The isotropic kernel, the per-cell
moisture path and the level-set (directional) path read each cell's own
fuel; a code outside the table keeps the uniform
:cpp:`erf.fire.fuel_model_id`, as Rothermel does. With
:cpp:`moisture_dynamic` the table is rebuilt each step from the
domain-average moistures, and the per-cell path builds the state of the
cell's own fuel from the cell's moistures. The level-set path reads the
table, so there each fuel spreads at the domain-average moistures. Without the flag BEHAVE spreads
with the uniform fuel on every cell, as before.
``Exec/RegTests/FireBehaveFuelMap`` checks the rates on an SH5 and GR2 map
against closed-form multi-class values.

**Live herbaceous transfer.** A share :math:`T` of the live herbaceous load
:math:`w_{lh}` moves to the dead herbaceous class, linear in the live
herbaceous moisture :math:`M_{lh}` across the window from
:math:`M_{lo}` = :cpp:`erf.fire.behave.dynamic_transfer_lo` to
:math:`M_{hi}` = :cpp:`erf.fire.behave.dynamic_transfer_hi`:

.. math::

   T = \min\Bigl(1,\ \max\Bigl(0,\ \frac{M_{hi} - M_{lh}}{M_{hi} - M_{lo}}\Bigr)\Bigr),

so the whole load is dead at and below :math:`M_{lo}` and none of it at and
above :math:`M_{hi}`. The defaults 0.30 and 1.20 are the BEHAVE window, and
the run aborts unless :math:`M_{hi} > M_{lo}`. Only fuels with a live
herbaceous load respond: Anderson models 2, 4, 5, 7 and 10, and Scott and
Burgan GR1 to GR9, GS1 to GS4, SH1, SH9, TU1 and TU3. Anderson model 1
ignores both inputs. The transferred load keeps the live herbaceous
surface-area-to-volume ratio and takes the 1-h dead moisture (Scott and
Burgan, 2005). Under :cpp:`erf.fire.fuel_map.fuel_set = "scott_burgan40"`
the model starts from the fuel table before the table's own curing transfer
(:ref:`sec:ROS_FuelSets`), so the herbaceous load is transferred once, in
this window.

The ramp was hard-coded before September 2026 as :math:`1.333 - 1.11\,M_{lh}`,
the default window rounded to three digits. That moved up to
:math:`10^{-3}\,w_{lh}` more load just below :math:`M_{lh} = 1.20`, and
changed the rate of spread by at most 0.5 % for the Anderson models.
``ERF_GTestBehaveTransfer`` checks the ramp and that the window reaches the
model state; ``Exec/CanonicalTests/Fire/Fire_Behavior/ROS_Models/inputs_fire_phase13_behave_dynamic``
runs it per cell on Anderson model 5.

Two defects in the transfer were corrected in September 2026. For the
Scott-Burgan dynamic models BEHAVE was handed the table after its curing
transfer at :cpp:`erf.fire.moisture_live` and transferred the remainder
again, so at :math:`M_{lh} = 0.90` five ninths of the herbaceous load were
dead instead of one third. And the dead herbaceous class carried a fixed
moisture of 0.15 instead of the 1-h moisture, which damped fuels whose dead
moisture of extinction is near 0.15 almost to extinction once most of the
load had cured. With 1-h, 10-h and 100-h moistures of 6, 7 and 8 %, live
moistures from 0.30 to 1.50 and midflame winds of 0 to 5 m/s, the corrected
rate of spread is higher by up to 9, 24, 33, 15 and 21 % for Anderson
models 2, 4, 5, 7 and 10 (most at :math:`M_{lh} = 0.30`), and lower by up to
66 % for the GR and GS models (GR2 at :math:`M_{lh} = 0.90`) and by up to 8 %
for SH1, TU1 and TU3. SH9's no-wind rate rises by up to 83 % while its rate
at 5 m/s falls by up to 31 %: moving its cured load from the 1-h class
(750 1/ft) to the dead herbaceous class (1800 1/ft) raises the dead
surface-area-to-volume ratio past 1000 1/ft, where the fuel-class wind cap
(:cpp:`erf.fire.wind_limit = "fuel_class"`) drops from 500 to 300 ft/min.
Nothing changes at or above
:math:`M_{lh} = 1.20`, or for fuels without a live herbaceous load.
``ERF_GTestBehaveScottBurgan`` checks that GR2 at :math:`M_{lh} = 0.90`
carries :math:`w_{d1} + w_{lh}/3` of the untransferred table as dead load,
and that a fully cured herbaceous load behaves as 1-h fuel with the
herbaceous surface-area-to-volume ratio.

**Reference:**

- Andrews, P.L. (2018). The Rothermel surface fire spread model and associated developments: A comprehensive explanation. USDA Forest Service General Technical Report RMRS-GTR-371.

Per-Fuel Wind Height (Sub-phase A)
----------------------------------

Enabling :cpp:`erf.fire.use_per_fuel_wind_ht = true` causes wind extraction to use a per-fuel-category height following WRF-SFIRE :cpp:`fcwh` convention.

WRF-SFIRE defaults are 6.096 m for every fuel model, so the flag samples the wind at 6.096 m with or without a fuel map. Next to the :cpp:`wind_ref_ht` default of 6.1 m this changes little; with :cpp:`wind_ref_ht` = 10 or 20 m it lowers the wind the fire reads. Every reader of the wind's height follows it: the range checks of :cpp:`wind_sample_ht` and :cpp:`wind_sample_z0`, the ember drift, and the height of the wind handed to the dust coupling.

**Surface roughness:** the fire model does not carry a per-fuel roughness length.
The roughness of the wind profile is the surface-layer value :cpp:`erf.most.z0`,
and the two-height log interpolation of the sampled wind uses
:cpp:`erf.fire.wind_sample_z0`. The canopy reduction from the reference height to
the midflame wind is the Wind Adjustment Factor (:cpp:`erf.fire.waf_formula`),
which is a function of fuel bed depth, not of roughness.

**References:**

- WRF-SFIRE :cpp:`module_fr_sfire_phys.F`
- Andrews, P.L. (1986). BEHAVE: Fire Behavior Prediction and Fuel Modeling System. USDA Forest Service General Technical Report INT-194.

Hybrid Model
------------

Setting :cpp:`erf.fire.ros_model = "hybrid"` evaluates two of the models above on every fire cell and blends them with a per-cell weight :math:`w \in [0, 1]`:

.. math::

   R = (1 - w)\, R_{\text{primary}} + w\, R_{\text{secondary}}

The primary and secondary models are named with :cpp:`erf.fire.hybrid.primary` and :cpp:`erf.fire.hybrid.secondary` and may be any two distinct members of ``rothermel``, ``behave``, ``macarthur``, ``cheney_gould``, ``grass_simple``, ``fbp`` and ``balbi`` (not ``hybrid`` or ``prescribed``; ``cheney_gould`` and ``grass_simple`` share one grass state and may not be paired, which the run refuses at start-up); each keeps its own parameter block (for example :cpp:`erf.fire.balbi.*`). Where :math:`w` is exactly 0 or 1 the blend reproduces the single-model result bit for bit, which is what the identity decks in ``Exec/RegTests/FireRosComparison`` check.

With an FBP member on the directional level-set path the subcycle is set from the larger of the blended field's maximum and the FBP scalar bound; a hybrid stage, :math:`w B_{FBP} + (1 - w) R_{other}`, can exceed that by a few percent where the FBP head is held below its bound by an opposing slope, which the default :cpp:`erf.fire.levelset.cfl` of 0.4 absorbs.

The weight comes from :cpp:`erf.fire.hybrid.selector`:

* ``region``: :math:`w = 1` inside the rectangle :cpp:`erf.fire.hybrid.region = x_lo y_lo x_hi y_hi` and 0 outside. A positive :cpp:`erf.fire.hybrid.blend_width` [m] replaces the step with a linear ramp centred on the rectangle edge.
* ``fuel``: :math:`w = 1` on cells whose fuel code is listed in :cpp:`erf.fire.hybrid.secondary_fuel_codes`, 0 elsewhere. Requires a spatial fuel map.
* ``structure``: :math:`w = 1` on cells within :cpp:`erf.fire.hybrid.structure_distance` [m] of a structure cell, 0 elsewhere, with the same optional :cpp:`blend_width` ramp centred on that distance. Structure cells are those whose height in the building heightmap :cpp:`erf.fire.hybrid.structure_file` (default: :cpp:`erf.buildings_file_name`, the same file the immersed-forcing buildings use) exceeds :cpp:`erf.fire.hybrid.structure_min_height`. The file is in the ERF terrain text format and is sampled onto fire cell centres by nearest point, so footprints keep their edges; the sampled height is written to the fire plotfile as ``fire_structure_height``.
* ``wind``: :math:`w` rises linearly from 0 at :cpp:`erf.fire.hybrid.wind_lo` to 1 at :cpp:`erf.fire.hybrid.wind_hi` [m/s] of effective wind speed, rebuilt every fire step. This hands the high-wind regime to a model without a wind-speed cap.

The weight is written to the fire plotfile as ``fire_ros_model_weight``. With :cpp:`erf.fire.directional_ros` the hybrid runs on the direction-dependent level-set path: both members are rebuilt along the front normal at every Runge-Kutta stage and blended there, so each keeps its own head, flank and backing behaviour.

Arrival-time probes
```````````````````

:cpp:`erf.fire.probes = x1 y1 x2 y2 ...` [m] lists points at which the fire arrival time is reported. Each probe prints one ``[FIRE PROBE]`` line on the fire step its cell first burns, which is what the obstacle regtest in ``Exec/RegTests/FireHybridObstacles`` tabulates. Probes work with every ROS model, not only the hybrid.

Per-fuel Rothermel coefficients
```````````````````````````````

By default the Rothermel kernel uses the coefficients of the domain :cpp:`erf.fire.fuel_model_id` on every cell, even when a spatial fuel map is loaded; only the heat flux and the Balbi kernels look the map up per cell. Setting :cpp:`erf.fire.rothermel_per_fuel = true` builds a per-code coefficient table (code 0 gives zero spread, codes 1-13 the Anderson models at the current dead fuel moistures, rebuilt each step when :cpp:`moisture_dynamic` is on) and evaluates the Rothermel rate of spread with the coefficients of each cell's own fuel code. Without a fuel map the flag has no effect. With :cpp:`erf.fire.ros_model = "behave"` (or a BEHAVE hybrid member) the same flag builds a per-code BEHAVE state table and BEHAVE spreads each cell with its own fuel (see the BEHAVE section).

Model Selection Guide
---------------------

.. list-table::
   :widths: 30 20 50
   :header-rows: 1

   * - Fuel Context
     - Recommended :cpp:`ros_model`
     - Rationale
   * - North American FBFM13 fuels
     - :cpp:`rothermel`
     - Calibrated for US fuel types
   * - Australian open grassland
     - :cpp:`cheney_gould`
     - Empirically validated for Australian grasslands
   * - Mediterranean shrub or European fuels
     - :cpp:`balbi`
     - Physics-based, not region-specific
   * - Australian sclerophyll forest
     - :cpp:`macarthur`
     - Mark 5 calibration for Australian forest

Input Parameters
----------------

.. list-table::
   :widths: 35 15 15 35
   :header-rows: 1

   * - Parameter
     - Type
     - Default
     - Description
   * - :cpp:`erf.fire.ros_model`
     - String
     - "rothermel"
     - ROS model selection ("rothermel", "macarthur", "balbi", "cheney_gould", "behave", "hybrid")
   * - :cpp:`erf.fire.rothermel_per_fuel`
     - Boolean
     - false
     - Rothermel and BEHAVE: evaluate the per-cell coefficients (state) from the spatial fuel map
   * - :cpp:`erf.fire.hybrid.primary`
     - String
     - "rothermel"
     - Hybrid: model used where the weight is 0
   * - :cpp:`erf.fire.hybrid.secondary`
     - String
     - "balbi"
     - Hybrid: model used where the weight is 1
   * - :cpp:`erf.fire.hybrid.selector`
     - String
     - "region"
     - Hybrid: how the weight is set ("region", "fuel", "structure", "wind")
   * - :cpp:`erf.fire.hybrid.region`
     - 4 Reals
     - none
     - Hybrid: rectangle x_lo y_lo x_hi y_hi [m] that takes the secondary model (selector = region)
   * - :cpp:`erf.fire.hybrid.blend_width`
     - Real
     - 0.0
     - Hybrid: linear ramp width [m] across the region edge; 0 = step
   * - :cpp:`erf.fire.hybrid.secondary_fuel_codes`
     - Integers
     - none
     - Hybrid: fuel codes that take the secondary model (selector = fuel)
   * - :cpp:`erf.fire.hybrid.structure_file`
     - String
     - erf.buildings_file_name
     - Hybrid: building heightmap in ERF terrain text format (selector = structure)
   * - :cpp:`erf.fire.hybrid.structure_min_height`
     - Real
     - 0.5
     - Hybrid: height [m] above which a sampled cell counts as a structure
   * - :cpp:`erf.fire.hybrid.structure_distance`
     - Real
     - 10.0
     - Hybrid: distance [m] from a structure cell within which the secondary model applies
   * - :cpp:`erf.fire.hybrid.wind_lo`
     - Real
     - 8.0
     - Hybrid: effective wind speed [m/s] at and below which the weight is 0 (selector = wind)
   * - :cpp:`erf.fire.hybrid.wind_hi`
     - Real
     - 12.0
     - Hybrid: effective wind speed [m/s] at and above which the weight is 1 (selector = wind)
   * - :cpp:`erf.fire.probes`
     - Reals
     - none
     - Flat list of x y points [m] whose fire arrival time is printed once
   * - :cpp:`erf.fire.use_per_fuel_wind_ht`
     - Boolean
     - false
     - Enable per-fuel wind extraction height (WRF-SFIRE :cpp:`fcwh`)
   * - :cpp:`erf.fire.balbi.T_a`
     - Real
     - 300.0
     - Balbi: ambient temperature [K]
   * - :cpp:`erf.fire.balbi.T_f`
     - Real
     - 1000.0
     - Balbi: mean flame temperature [K]
   * - :cpp:`erf.fire.balbi.T_i`
     - Real
     - 600.0
     - Balbi: ignition temperature [K]
   * - :cpp:`erf.fire.balbi.delta_H`
     - Real
     - 2.26e6
     - Balbi: latent heat of vaporisation [J/kg]
   * - :cpp:`erf.fire.balbi.C_pf`
     - Real
     - 1800.0
     - Balbi: specific heat of dry fuel [J/(kg·K)]
   * - :cpp:`erf.fire.balbi.r_00`
     - Real
     - 2.5e-4
     - Balbi: radiation length scale [m]
   * - :cpp:`erf.fire.balbi.tau_0`
     - Real
     - 75591.0
     - Balbi: residence time coefficient [s/m]
   * - :cpp:`erf.fire.cheney_gould.moisture`
     - Real
     - 10.0
     - Cheney-Gould: dead fine fuel moisture [%]
   * - :cpp:`erf.fire.cheney_gould.curing`
     - Real
     - 1.0
     - Cheney-Gould: degree of curing [0-1]
   * - :cpp:`erf.fire.behave.dynamic_transfer_lo`
     - Real
     - 0.30
     - BEHAVE: live herbaceous moisture at and below which the whole live herbaceous load transfers to dead [fraction]
   * - :cpp:`erf.fire.behave.dynamic_transfer_hi`
     - Real
     - 1.20
     - BEHAVE: live herbaceous moisture at and above which none transfers [fraction]; must exceed dynamic_transfer_lo

Limitations
-----------

- The MacArthur formula includes no slope term; slope influence enters only through terrain wind corrections applied before ROS computation.

- The default Balbi formulation is the steady explicit form of Balbi (2009): it carries no no-wind radiative base spread (:math:`R \to 0` as wind and slope vanish) and saturates at :math:`2A` for large flame tilt. Select :cpp:`erf.fire.balbi.formulation = "2020"` for the convective-radiative form, which has neither limitation.

- Without :cpp:`erf.fire.balbi.directional`, the Balbi flame tilt uses the wind magnitude and the slope magnitude :math:`|\nabla z|`, so the ROS field is isotropic and downslope spread is enhanced in the same way as upslope spread.

- The Balbi (2020) form uses the 1-hr dead fuel load and the fuel particle density of the selected fuel model, plus whatever fraction of the live herbaceous load :cpp:`erf.fire.balbi.herb_curing` declares cured. Coarse dead fuels and uncured live fuels do not enter it.

- Without :cpp:`erf.fire.balbi.use_moisture_extinction`, neither Balbi formulation extinguishes on wet fuel: the rate of spread falls with moisture but never reaches zero.

- All ROS models except Balbi with :cpp:`wind_source = "reference"` consume the midflame wind after the Wind Adjustment Factor, which is a Rothermel calibration construct.

- The Cheney-Gould kernel uses domain-wide moisture and curing values (the deck's, or the domain-average 1-h moisture with dynamic moisture); per-cell moisture is not passed into the kernel.

- Per-fuel wind height (:cpp:`use_per_fuel_wind_ht = true`) uses WRF-SFIRE default :math:`\text{fcwh} = 6.096` m for all 13 Anderson fuel models, which produces the same result as :cpp:`wind_ref_ht = 6.096` m unless the table is customised. Custom :cpp:`fcwh` values are not yet exposed through ParmParse.

- All four ROS models use the same effective midflame wind (:cpp:`fire_wind_eff`) after global WAF and terrain corrections. The WAF is derived from the global :cpp:`fuel_model_id` fuel bed depth, not from per-cell fuel bed depth when a spatial fuel map is loaded.

- Unless :cpp:`erf.fire.rothermel_per_fuel = true`, the Rothermel kernel spreads with the domain :cpp:`fuel_model_id` on every cell of a spatial fuel map; a hybrid with the ``fuel`` selector and a Rothermel or BEHAVE member should set that flag so the member honours the map.

- The hybrid ``structure`` selector only chooses which model spreads near a building. It does not stop the fire at the footprint; treating structures as non-burnable and placing their heat correctly is separate work.

References
----------

- Rothermel, R.C. (1972). A Mathematical Model for Predicting Fire Spread in Wildland Fuels. USDA Forest Service Research Paper INT-115.

- McArthur, A.G. (1966). Weather and Grassland Fire Behaviour. Leaflet 100, Forestry and Timber Bureau, Canberra.

- Clark, T.L., Coen, J.L. &amp; Latham, D. (2004). Description of a coupled atmosphere-fire model. *International Journal of Wildland Fire*, 13, 49-63.

- Balbi, J.-H., Rossi, J.-L., Marcelli, T. &amp; Santoni, P.-A. (2009). A physical model for wildland fires. *Combustion and Flame*, 156(12), 2217-2230.

- Cheney, N.P., Gould, J.S. &amp; Catchpole, W.R. (1998). Prediction of fire spread in grasslands. *International Journal of Wildland Fire*, 8(1), 1-13.

- Andrews, P.L. (1986). BEHAVE: Fire Behavior Prediction and Fuel Modeling System. USDA Forest Service General Technical Report INT-194.

- Mandel, J. et al. (2011). A wildland fire model with data assimilation. *Mathematics and Computers in Simulation*, 79(3), 584-606.

Canadian Forest Fire Behavior Prediction System
-----------------------------------------------

:cpp:`erf.fire.ros_model = "fbp"` selects the rate of spread of the Canadian
FBP System (Forestry Canada Fire Danger Group, 1992; Wotton, Alexander and
Taylor, 2009) for one of its sixteen fuel types, :cpp:`erf.fire.fbp.fuel_type`
(C1 to C7 conifer, D1 deciduous, M1 to M4 mixedwood, S1 to S3 slash, O1a and
O1b grass). The surface rate is

.. math::

   R = a\bigl(1 - e^{-b\,\mathrm{ISI}}\bigr)^c \, \mathrm{BE}, \qquad
   \mathrm{ISI} = 0.208\, f(F)\, f(W), \qquad
   f(W) = \begin{cases} e^{0.05039\, W} & W \le 40 \\
                        12\,\bigl(1 - e^{-0.0818 (W - 28)}\bigr) & W > 40 \end{cases}

(FBP 1992 eq. 53, Wotton et al. 2009 eq. 53a; the high-wind branch was
missing before October 2026, so ISI kept growing exponentially above
40 km/h), with :math:`W` the 10 m open wind in km/h, :math:`f(F)` the function of the
Fine Fuel Moisture Code :cpp:`erf.fire.fbp.ffmc`, and the buildup effect
:math:`\mathrm{BE} = \exp[50 \ln q\,(1/\mathrm{BUI} - 1/\mathrm{BUI}_0)]`
from :cpp:`erf.fire.fbp.bui` (none for grass). The mixedwood types are
weighted between C2 and D1 by the percent conifer :cpp:`erf.fire.fbp.pc`
(the D1 share at 0.2 for M2) and between the dead-fir coefficients and D1 by
the percent dead fir :cpp:`erf.fire.fbp.pdf`; the grass types are scaled by
the curing factor of :cpp:`erf.fire.fbp.curing`. Slope enters as the system
prescribes: the zero-wind rate on the slope, :math:`\mathrm{SF} =
\exp[3.533\,(\mathrm{GS}/100)^{1.2}]` times the flat one, is inverted to
the ISI it implies and that to an equivalent wind, added to the wind before
the ISI is formed. On the level-set path with :cpp:`erf.fire.directional_ros`
the wind and slope along the front normal are used, so head, flank and
backing rates follow from the system. The indices are daily inputs, uniform
over the domain; the wind is the reference-height wind brought to 10 m with the
neutral log profile of :cpp:`erf.fire.wind_sample_z0`
(:cpp:`erf.fire.fbp.wind_source = "reference"`) or the midflame wind. C6 is given its
surface rate only. ``Exec/RegTests/FireFbp`` checks the head rate against an
independent implementation of the equations and the unit test
``ERF_GTestFbp`` their invariants.

.. _sec:ROS_FuelSets:

Fuel model sets
---------------

The rate-of-spread models take their fuel parameters from one of two sets,
selected with :cpp:`erf.fire.fuel_map.fuel_set`. The default,
``"anderson13"``, is the historical Anderson (1982) 13, addressed by codes
1 to 13 with anything else falling to model 1. ``"scott_burgan40"`` adds
the Scott and Burgan (2005) 40, the set LANDFIRE's FBFM40 rasters use:
codes 101 to 109 (GR grass), 121 to 124 (GS grass-shrub), 141 to 149 (SH
shrub), 161 to 165 (TU timber-understory), 181 to 189 (TL timber litter)
and 201 to 204 (SB slash-blowdown), with 91 to 99 non-burnable (urban,
snow, agriculture, water, barren). A fuel map or :cpp:`erf.fire.fuel_model_id`
may then carry either set's codes; 0 and 91 to 99 are non-burnable
without listing them in :cpp:`erf.fire.fuel_map.nonburnable_codes`. The
loads, surface-area-to-volume ratios, depths, moistures of extinction and
heat contents are the published table (``ERF_FuelModels.H``), and the
dynamic models (those with a live herbaceous load) move their cured
herbaceous load to the 1-h dead class at :cpp:`erf.fire.moisture_live`,
fully cured at 30% and not at all at 120%, the BEHAVE and FARSITE
transfer; the 1-h surface-area-to-volume ratio is kept for the transferred
load, since the single-class Rothermel path carries one dead ratio. The
BEHAVE model reads the table before this transfer and moves the cured load
into its own dead herbaceous class (:ref:`sec:ROS_Behave`), so the load is
transferred once. Every
per-fuel table (Rothermel, Balbi, wind height, burnout time) is indexed by
a slot with the Anderson models at their own codes, so the historical
lookups are unchanged; the Scott-Burgan models take the wind heights and
the burnout times of their crosswalked Anderson model.

:cpp:`erf.fire.fuel_map.sb40_crosswalk = true` instead translates the 40
to the 13 when the map is read, with the commonly used crosswalk (GR1 and
GR2 to 1; GR3 to GR9 to 3; GS1 to GS3 to 2, GS4 to 4; SH1 and SH6 to 5,
SH2 to SH4 and SH8 to 6, SH5, SH7 and SH9 to 4; TU1 to 8, TU2 to TU5 to
10; TL1 to TL4 and TL7 to 8, TL5, TL6, TL8 and TL9 to 9; SB1 and SB2 to
11, SB3 to 12, SB4 to 13), which is how the Community Fire Behavior Model
runs LANDFIRE data (Jiménez y Muñoz et al., 2026).
:cpp:`erf.fire.fuel_map.load_from_map = true` starts each cell with its own
model's fuel load instead of the uniform model's, which matters as soon as
the map mixes light and heavy fuels. ``Exec/RegTests/FireScottBurgan``
checks the table, the per-cell loads, the non-burnable codes and the
crosswalk.

.. _sec:ROS_CustomFuel:

Fuel models defined in the deck
-------------------------------

A fuel complex in neither published set is described in the input deck.
:cpp:`erf.fire.custom_fuel.codes` lists the codes to define, each of which
must lie in 1000 to 1015, and one block per code gives its properties:

.. code-block:: python

   erf.fire.custom_fuel.codes = 1000 1001
   erf.fire.custom_fuel.1000.name                   = coastal_scrub
   erf.fire.custom_fuel.1000.w_1h_kg_m2             = 0.60
   erf.fire.custom_fuel.1000.sav_1h_1_m             = 5000.0
   erf.fire.custom_fuel.1000.depth_m                = 0.60
   erf.fire.custom_fuel.1000.moisture_ext           = 0.25
   erf.fire.custom_fuel.1000.heat_content_J_kg      = 1.86e7
   erf.fire.custom_fuel.1000.density_kg_m3 = 512.0

The properties are given in SI, the units a fuel measurement is reported
in, and converted once to the units ``FuelModelParams`` carries
internally, so a deck never states a load in lb/ft² or a
surface-area-to-volume ratio in ft⁻¹. ``w_1h_kg_m2``, ``sav_1h_1_m``,
``depth_m``, ``moisture_ext`` and ``heat_content_J_kg`` are required; the
10-h, 100-h, live herbaceous and live woody loads, the live
surface-area-to-volume ratios, the particle density and the flaming burn
time default. Every property is range-checked at start-up against the
range the input table below states, and a value outside it stops the run
naming the input rather than being clamped. A bed depth at or below
0.01 m is rejected in particular, since the Balbi models return zero
spread there without a word.

A deck-defined code takes a fuel table slot above the published sets
(1000 maps to slot 54) and is recognised under either fuel set, so one fuel
raster may mix deck-defined codes with the Anderson 13 or with the Scott
and Burgan 40 and one front crosses between them with no seam.

How far the code reaches depends on how it is used. As the uniform model,
:cpp:`erf.fire.fuel_model_id`, it is a published model's equal: all six
rate-of-spread models build their uniform state from the same
``FuelModelParams`` and respond to it. Per cell from a fuel map, only the
models with a per-fuel coefficient table evaluate it — Rothermel and BEHAVE
under :cpp:`erf.fire.rothermel_per_fuel`, on the isotropic and the level-set
paths alike, and Balbi. MacArthur, Cheney-Gould and FBP hold one
uniform state for the whole grid whatever the map says, so a code in a
raster does not change their rate; that is a limit of those models'
plumbing rather than of the fuel table. The heat flux, the per-cell fuel
load, the flame residence time and the burnout time read the slot tables per
cell in every case.

The wind adjustment factor is a field on a fuel map, not a scalar. Both
formulas (:cpp:`erf.fire.waf_formula`) are a function of the fuel bed depth
alone, so a 1 ft grass bed and a 2.3 ft slash bed do not see the same
midflame wind; taking the depth from :cpp:`erf.fire.fuel_model_id` reduced
the whole grid by one factor that the raster could not change. Wherever a
fuel map is read the factor now comes from the cell's own bed depth, whatever
rate-of-spread model is in use, and the rate of spread carries it.

The Byram fireline intensity and the Byram (1959) flame length that follows it
likewise come from the cell's own model: the heat content wherever a map is
read, and, under :cpp:`erf.fire.fuel_map.load_from_map`, the initial load
each cell was started with. Byram's :math:`I_B = h\,(w_0 - w)\,R` differences
the initial load against the remaining one, so a uniform :math:`w_0` against
a per-cell :math:`w` was not a scaling error but a different fire: where the
uniform model was the lighter of the two the difference clamped and the
intensity came out exactly zero. This is not confined to the plot file —
:cpp:`fire_fireline_intensity` launches the Albini embers, sets the flame
temperature and the flame tilt, and is the surface intensity the crown
criterion is tested against. With :cpp:`load_from_map` off every cell still
starts at the load of :cpp:`erf.fire.fuel_model_id`, which is then the
correct initial load to difference against.

A code in the custom range that no block defines is rejected: the raster is
checked when it is read, and :cpp:`erf.fire.fuel_model_id` when the uniform
properties are first taken, so it can never fall through to a published
model's unknown-code default and burn as grass. A code listed in
:cpp:`erf.fire.fuel_map.nonburnable_codes` is exempt from the raster check,
since a fuel that never spreads needs no properties.

Two differences from a published model are worth stating. A deck-defined
model has no herbaceous curing transfer: the loads given are the loads
used, whatever :cpp:`erf.fire.moisture_live` is, and the BEHAVE path reads
the same entry. And :cpp:`erf.fire.burnout_model = "sfire"` has no
published burn time to fall back on, so a deck-defined code used with it
must set ``burnout_time_s``; the run stops if it does not.

``Exec/RegTests/FireCustomFuel`` checks that a deck-defined model written
out in SI from the Anderson table reproduces the compiled model, that a
raster mixing a published set with a deck-defined code starts with each
cell's own load and burns both with their own rates, that a coarse woody
bed spreads more slowly than grass, and that every range check aborts.
