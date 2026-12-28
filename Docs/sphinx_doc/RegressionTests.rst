
.. _RegressionTests:

Regression Tests
================

This page covers complete ERF regression cases. For focused GoogleTest cases,
see :ref:`UnitTests`.

ERF runs a set of CMake regression tests on every pull request. These tests use
the AMReX version in the ERF submodule. Nightly GNU Make tests use an AMReX
build configured for the nightly environment.

Results from the nightly CPU tests can be found here: `CPU tests`_

Results from the nightly GPU tests can be found here: `GPU tests`_

.. _`CPU tests`: https://ccse.lbl.gov/pub/RegressionTesting1/ERF

.. _`GPU tests`: https://ccse.lbl.gov/pub/GpuRegressionTesting/ERF

The following problems are currently tested in the CI:

+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| Test                          | nx ny nz | xbc      | ybc      | zbc        | Ext   | Other                           |
+===============================+==========+==========+==========+============+=======+=================================+
| Bubble_Density_Current        | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | moist bubble                    |
|                               |          | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| AnelasticWallDiffusion_X/Y/Z  | 8 12 17  |NoSlipWall|NoSlipWall| NoSlipWall | None  | rotated stationary linear-theta |
|                               |          |          |          |            |       | wall-diffusion tests            |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ImmersedLES2LevAverageDown    | 16 8  20 | Periodic | Periodic | NoSlipWall | None  | two-level immersed LES; coarse  |
| (and _Plain)                  |          |          |          | SlipWall   |       | cells vs fluid-mass fine average|
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ImmersedLES2LevHeatBalance    | 16 8  20 | Periodic | Periodic | NoSlipWall | None  | two-level immersed LES, patch   |
| (and _Freeze, _LogLaw)        |          |          |          | SlipWall   |       | edges cross the surface; mean   |
|                               |          |          |          |            |       | theta holds (implicit proj.)    |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ImmersedForm7Equivalence      | 8 8 50   | Periodic | Periodic | MOST       | None  | neutral k-eqn ABL: fraction-    |
| (and _Legacy)                 | 8 8 52   |          |          | SlipWall   |       | stress law over a face-aligned  |
|                               |          |          |          |            |       | immersed plane vs flat ground   |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| CouetteFlow_x                 | 32 4  16 | Periodic | Periodic | NoSlipWall | None  | inhomogeneous                   |
|                               |          |          |          | NoSlipWall |       | bc at zhi (u = 2)               |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| CouetteFlow_y                 | 4 32  16 | Periodic | Periodic | NoSlipWall | None  | inhomogeneous                   |
|                               |          |          |          | NoSlipWall |       | bc at zhi (v = 2)               |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| CouetteFlow_ImplicitCF        | 4 4 32   | Periodic | Periodic | NoSlipWall | None  | two levels: fine patch over the |
|                               |          |          |          | NoSlipWall |       | lower half; implicit vertical   |
|                               |          |          |          |            |       | diffusion closed at the c/f bdy |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| MoistDiffusion_ImplicitCF     | 4 4 32   | Periodic | Periodic | SlipWall   | None  | as CouetteFlow_ImplicitCF, for  |
|                               |          |          |          | SlipWall   |       | the implicit moisture solve     |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| TwoWay_FourLevels_PartialDepth| 40 28 40 | Periodic | Periodic | SlipWall   | None  | four levels, two-way coupling;  |
|                               |          |          |          | SlipWall   |       | levels 1 and 2 are made from    |
|                               |          |          |          |            |       | scratch twice (iterate_grids)   |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent                | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |          | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2          | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | terrain_type = StaticFittedMesh |
|                               |          | Outflow  |          | SlipWall   |       | uses zlevels                    |
|                               |          | Outflow  |          | SlipWall   |       | detJ = 2 everywhere             |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2_nosub    | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | terrain_type = StaticFittedMesh |
|                               |          | Outflow  |          | SlipWall   |       | uses zlevels                    |
|                               |          |          |          |            |       | detJ = 2 everywhere             |
|                               |          |          |          |            |       | no substepping                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2_MT       | 256 4 64 | Symmetry | Periodic | SlipWall   | None  | terrain_type = MovingFittedMesh |
|                               |          | Outflow  |          | SlipWall   |       | uses zlevels                    |
|                               |          | Outflow  |          | SlipWall   |       | detJ = 2 everywhere             |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral                   | 4 4 400  | Periodic | Periodic | NoSlipWall | Geo   | +Coriolis                       |
|                               |          |          |          | SlipWall   |       | +gravity                        |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexAdvecting     | 48 48  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexStationary    | 48 48  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| MSF_NoSub_IsentropicVortexAdv | 48 48  4 | Periodic | Periodic | SlipWall   | None  | tests map factors               |
|                               |          |          |          | SlipWall   |       | without substepping             |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| MSF_Sub_IsentropicVortexAdv   | 48 48  4 | Periodic | Periodic | SlipWall   | None  | tests map factors               |
|                               |          |          |          | SlipWall   |       | with substepping                |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| PoiseuilleFlow_x              | 32 4  16 | Periodic | Periodic | NoSlipWall | GradP |                                 |
|                               |          |          |          | NoSlipWall | in x  |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| PoiseuilleFlow_y              | 4 32  16 | Periodic | Periodic | NoSlipWall | GradP |                                 |
|                               |          |          |          | NoSlipWall | in y  |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| RayleighDamping               | 64  4 64 | Periodic | Periodic | SlipWall   | None  | Rayleigh damping                |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvectionUniformU       | 64 64  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvectionShearedU       | 64  4 64 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order2          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Centered_2nd"                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order3          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Upwind_3rd"                    |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order4          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Centered_4th"                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order5          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Upwind_5th"                    |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvDiff_order6          | 32 32 32 | Periodic | Periodic | SlipWall   | None  | advection + diffusion           |
|                               |          |          |          | SlipWall   |       | "Centered_6th"                  |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarDiffusionGaussian       | 16 16 16 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ScalarDiffusionSine           | 16 16  4 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvecting          | 16 16 16 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvectingDiffusing | 16 16 16 | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |          |          |          | SlipWall   |       |                                 |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ParticleAdvect_AMR1_box       | 128 4 32 | Inflow   | Periodic | SlipWall   | None  | particle advection, 1 AMR level |
|                               |          | Outflow  |          | SlipWall   |       | static box tagging, partial z   |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ParticleAdvect_AMR1_pcount    | 128 4 32 | Inflow   | Periodic | SlipWall   | None  | particle advection, 1 AMR level |
|                               |          | Outflow  |          | SlipWall   |       | particle-count tagging          |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+
| ParticleAdvect_AMR2_pcount    | 128 4 32 | Inflow   | Periodic | SlipWall   | None  | particle advection, 2 AMR levels|
|                               |          | Outflow  |          | SlipWall   |       | particle-count tagging          |
+-------------------------------+----------+----------+----------+------------+-------+---------------------------------+

while the following tests are run nightly:

+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Test                          | nx ny nz    | xbc      | ybc      | zbc        | Ext   | Other                           |
+===============================+=============+==========+==========+============+=======+=================================+
| ABL-Deardorff                 | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-Deardorff-OMP             | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-MOST                      | 64 64 64    | Periodic | Periodic | SurfLay    | None  | LES with MOST bc                |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-MOST-OMP                  | 64 64 64    | Periodic | Periodic | SurfLay    | None  | LES with MOST bc                |
|                               |             |          |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-MYNN                      | 2  2  64    | Periodic | Periodic | SurfLay    | None  | MYNN2.5 Model                   |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-Smag                      | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ABL-Smag-OMP                  | 64 64 64    | Periodic | Periodic | NoSlipWall | None  | LES                             |
|                               |             |          |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Bomex                         | 32 32 100   | Periodic | Periodic | SurfLay    | None  | Kessler_NoRain                  |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Bubble_Kessler                | 100 4 100   | SlipWall | Periodic | SlipWall   | None  | Kessler                         |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| Bubble_Kessler_NoRain         | 200 4 100   | SlipWall | Periodic | SlipWall   | None  | Kessler_NoRain                  |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent                | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent-OMP            | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_Terrain        | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | terrain_type = StaticFittedMesh |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_Terrain-OMP    | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | terrain_type = StaticFittedMesh |
|                               |             | Outflow  |          | SlipWall   |       | uses OpenMP                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_anelastic      | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | anelastic                       |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| DensityCurrent_detJ2          | 256 4 64    | Symmetry | Periodic | SlipWall   | None  | +gravity                        |
|                               |             | Outflow  |          | SlipWall   |       | uses z_levels                   |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_custom            | 12 10 400   | Periodic | Periodic | NoSlipWall | Geo   | custom init                     |
|                               |             |          |          | SlipWall   | Cor   |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_ideal             | 12 10 400   | Periodic | Periodic | NoSlipWall | Geo   | init from ideal                 |
|                               |             |          |          | SlipWall   | Cor   | wrfinput file                   |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_input_sounding    | 4 4 400     | Periodic | Periodic | NoSlipWall | Geo   | init from                       |
|                               |             |          |          | SlipWall   | Cor   | input_sounding                  |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| EkmanSpiral_restart           | 4 4 400     | Periodic | Periodic | NoSlipWall | Geo   | restart test                    |
|                               |             |          |          | SlipWall   | Cor   |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexAdvecting     | 48 48  4    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| IsentropicVortexStationary    | 48 48  4    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| MetGrid                       | 140 80 100  | Outflow  | Outflow  | SurfLay    | None  | init from                       |
|                               |             |          |          | SlipWall   |       | metgrid file                    |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| MovingTerrain_nosub           | 40  8  79   | Periodic | Periodic | SlipWall   | None  | terrain_type = MovingFittedMesh |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| NoahMP_Ideal                  | 4  4  32    | Periodic | Periodic | SurfLay    | None  | Noah-MP land model, init from   |
|                               |             |          |          | SlipWall   |       | input_sounding                  |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ParticlesOverWoA              | 256 8  64   | Inflow   | Periodic | SlipWall   | None  | particle                        |
|                               |             | Outflow  |          | SlipWall   |       | advection                       |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvecDiffDoubleDen      | 32 32 32    | Periodic | Periodic | SlipWall   | None  | Density = 2                     |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| ScalarAdvecDiffUniformU       | 32 32 32    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvecting          | 64 64 64    | Periodic | Periodic | SlipWall   | None  |                                 |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TaylorGreenAdvDiffDoubleDen   | 64 64 64    | Periodic | Periodic | SlipWall   | None  | Density = 2                     |
|                               |             |          |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TurbulentInflow               | 64 16 32    | Inflow   | Periodic | SurfLay    | None  | LES                             |
|                               |             | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| TurbulentInflow_anelastic     | 64 16 32    | Inflow   | Periodic | SurfLay    | None  | LES                             |
|                               |             | Outflow  |          | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test                      | 200 200 176 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-OMP                  | 200 200 176 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test_restart              | 200 200 176 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       |                                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-RRTMGP+NOAHMP        | 100 100  79 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       | uses RRTMGP+NOAHMP              |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-RRTMGP+SLM           | 100 100  79 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput              |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       | uses RRTMGP+SLM                 |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+
| WPS_Test-ML_Interp            | 100 100  79 | wrfbdy   | wrfbdy   | NoSlipWall | None  | init from wrfinput;             |
|                               |             | wrfbdy   | wrfbdy   | SlipWall   |       | max_level=1                     |
+-------------------------------+-------------+----------+----------+------------+-------+---------------------------------+

More details about the CI tests are given below.

Scalar Advection by Uniform Flow in XY Plane
------------------------------------------------
This tests scalar advection with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarAdvectionUniformU`_

.. _`Tests/test_files/ScalarAdvectionUniformU`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarAdvectionUniformU

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a2| image:: figures/tests/scalar_advec_uniform_u_start.png
        :width: 200

.. |b2| image:: figures/tests/scalar_advec_uniform_u_end.png
        :width: 200

.. _fig:scalar_advection_uniform_u:

.. table:: X-Y slice of a 2-d cylindrical blob in a uniform velocity field (10,5,0)

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a2|                         |                        |b2|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps.                  |
   +-----------------------------------------------------+------------------------------------------------------+

Scalar Advection by Sheared Flow
------------------------------------------------
This tests scalar advection with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarAdvectionShearedU`_

.. _`Tests/test_files/ScalarAdvectionShearedU`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarAdvectionShearedU

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a3| image:: figures/tests/scalar_advec_sheared_u_start.png
        :width: 200

.. |b3| image:: figures/tests/scalar_advec_sheared_u_end.png
        :width: 200

.. _fig:scalar_advection_sheared_u:

.. table:: X-Z slice of a 2-d cylindrical blob in a uniform shearing velocity field (8 log( (z+z0)/z0 ) / log ( (zref+z0)/z0 )
   with z0 = 0.1 and zref = 80 in a triply periodic domain 8x8x8

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a3|                         |                        |b3|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 80 steps                   |
   +-----------------------------------------------------+------------------------------------------------------+

Scalar Diffusion: Sphere of Scalar
------------------------------------------------
This tests scalar diffusion with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarDiffusionGaussian`_

.. _`Tests/test_files/ScalarDiffusionGaussian`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarDiffusionGaussian

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a5| image:: figures/tests/scalar_diff_start.png
        :width: 300

.. |b5| image:: figures/tests/scalar_diff_end.png
        :width: 300

.. _fig:scalar_diffusion_gaussian:

.. table:: Diffusion of a spherical blob of scalar

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a5|                         |                        |b5|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps (t = 0.01).       |
   +-----------------------------------------------------+------------------------------------------------------+

Scalar Diffusion: Sinusoidal Variation of Scalar
------------------------------------------------
This tests scalar diffusion with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location: `Tests/test_files/ScalarDiffusionSine`_

.. _`Tests/test_files/ScalarDiffusionSine`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarDiffusionSine

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a6| image:: figures/tests/scalar_diff_sine_start.png
        :width: 300

.. |b6| image:: figures/tests/scalar_diff_sine_end.png
        :width: 300

.. _fig:scalar_diffusion_sine:

.. table:: Diffusion of a scalar initialized as sin(x)

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a6|                         |                        |b6|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps (t = 0.2).        |
   +-----------------------------------------------------+------------------------------------------------------+


Scalar Advection/Diffusion by Uniform Flow With Different Spatial Orders
------------------------------------------------------------------------
This tests scalar advection and diffusion with periodic boundaries in the lateral directions and slip walls at low and high z.

Test Location (for 2nd order): `Tests/test_files/ScalarAdvDiff_order2`_

.. _`Tests/test_files/ScalarAdvDiff_order2`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarAdvDiff_order2

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff

.. |a7| image:: figures/tests/scalar_advec_diff_start.png
        :width: 300

.. |b7| image:: figures/tests/scalar_advec_diff_end.png
        :width: 300

.. _fig:scalar_diffusion_uniform:

.. table:: Advection and diffusion of a spherical blob in a uniform velocity field (100,0,0)

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a7|                         |                        |b7|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Scalar concentration at t=0.                      |   Scalar concentration at 20 steps (t = 0.01).       |
   +-----------------------------------------------------+------------------------------------------------------+

Rayleigh Damping
----------------

This tests Rayleigh damping.  The problem is initialized as in the shear flow case, then
Rayleigh damping is applied with a target mean profile of (2,1,0).

Test Location: `Tests/test_files/RayleighDamping`_

.. _`Tests/test_files/RayleighDamping`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/RayleighDamping

Problem Location: `Exec/RegTests/ScalarAdvDiff`_

.. _`Exec/RegTests/ScalarAdvDiff`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/ScalarAdvDiff


Isentropic Vortex: Stationary
-----------------------------
This tests advection of an isentropic vortex with triply periodic boundaries.

Test Location: `Tests/test_files/IsentropicVortexStationary`_

.. _`Tests/test_files/IsentropicVortexStationary`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IsentropicVortexStationary

Problem Location: `Exec/RegTests/IsentropicVortex`_

.. _`Exec/RegTests/IsentropicVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/IsentropicVortex

Isentropic Vortex: Advecting
----------------------------
This tests advection of an isentropic vortex with triply periodic boundaries.

Test Location: `Tests/test_files/IsentropicVortexAdvecting`_

.. _`Tests/test_files/IsentropicVortexAdvecting`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IsentropicVortexAdvecting

Problem Location: `Exec/RegTests/IsentropicVortex`_

.. _`Exec/RegTests/IsentropicVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/IsentropicVortex

Taylor Green Vortex: Advection
------------------------------------------------
This tests advection and diffusion with triply periodic boundaries.

Test Location: `Tests/test_files/TaylorGreenAdvecting`_

.. _`Tests/test_files/TaylorGreenAdvecting`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TaylorGreenAdvecting

Problem Location: `Exec/RegTests/TaylorGreenVortex`_

.. _`Exec/RegTests/TaylorGreenVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/TaylorGreenVortex

Taylor Green Vortex: Advection and Diffusion
------------------------------------------------
This tests advection and diffusion with triply periodic boundaries.

Test Location: `Tests/test_files/TaylorGreenAdvectingDiffusing`_

.. _`Tests/test_files/TaylorGreenAdvectingDiffusing`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TaylorGreenAdvectingDiffusing

Problem Location: `Exec/RegTests/TaylorGreenVortex`_

.. _`Exec/RegTests/TaylorGreenVortex`: https://github.com/erf-model/ERF/tree/development/Exec/RegTests/TaylorGreenVortex

.. |a8| image:: figures/tests/TGV_start.png
        :width: 300

.. |b8| image:: figures/tests/TGV_end.png
        :width: 300

.. _fig:taylor_green_vortex:

.. table:: Scalar concentration

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a8|                         |                        |b8|                          |
   +-----------------------------------------------------+------------------------------------------------------+
   |   Flow field at t=0.                                |   Flow field at 10 steps (t = 1.6).                  |
   +-----------------------------------------------------+------------------------------------------------------+

Couette Flow (x-direction)
---------------------------

This tests Couette flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  At the high-z boundary
the velocity is specified to be :math:`U = (2,0,0)`.   The steady solution for this problem is
:math:`U = (z/8,0,0)` in the domain which is 16 units high in z.

Test Location: `Tests/test_files/CouetteFlow_x`_

.. _`Tests/test_files/CouetteFlow_x`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/CouetteFlow_x

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Couette Flow (y-direction)
---------------------------

This tests Couette flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  At the high-z boundary
the velocity is specified to be :math:`U = (0,2,0)`.   The steady solution for this problem is
:math:`U = (0,z/8,0)` in the domain which is 16 units high in z.

Test Location: `Tests/test_files/CouetteFlow_y`_

.. _`Tests/test_files/CouetteFlow_y`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/CouetteFlow_y

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Couette Flow with a coarse/fine boundary in z
---------------------------------------------

This is Couette flow started from rest, driven by the lid at the high-z boundary
(:math:`U = (2,0,0)`), with a static refined patch that covers only the lower half of the column
(:math:`0 \le z \le 8` of 16).  The diffusion front from the lid therefore crosses a coarse/fine
boundary in z.  The vertical implicit solve is used in all three RK stages
(``erf.vert_implicit_fac = 1``) with a fine-level diffusion number of about 6, and each fine column
is closed at the coarse/fine boundary with the coarse data at the stage time.  The test compares
the plotfile after 50 coarse steps against a gold file.

Test Location: `Tests/test_files/CouetteFlow_ImplicitCF`_

.. _`Tests/test_files/CouetteFlow_ImplicitCF`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/CouetteFlow_ImplicitCF

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Moisture diffusion with a coarse/fine boundary in z
---------------------------------------------------

The companion of the test above for the implicit moisture solve, which is done after the
acoustic substeps (``ERF_ImplicitPost.H``) rather than before them.  A moist layer
(:math:`q_v = 10` g/kg above :math:`z = 12` of 16, dry below) at rest diffuses down
(``erf.alpha_C = 4``) through a static refined patch over the lower half of the column,
with the vertical implicit solve in all three RK stages and two-way coupling.  Each fine
column is closed at the coarse/fine boundary with the coarse data at the stage time.  The
test compares the plotfile after 200 coarse steps against a gold file.

Test Location: `Tests/test_files/MoistDiffusion_ImplicitCF`_

.. _`Tests/test_files/MoistDiffusion_ImplicitCF`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/MoistDiffusion_ImplicitCF

Four levels made from scratch twice, with two-way coupling
----------------------------------------------------------

A uniform anelastic flow on four levels (``amr.ref_ratio_vect = 2 2 1`` on each), every refined
level stopping below the domain top, with two-way coupling.  With ``amr.iterate_grids`` (the
default) AMReX builds the levels one at a time and then regenerates them all from level 0 once the
finest level exists; levels 1 and 2 grow by the proper-nesting buffer in that pass and are made
from scratch a second time, while level 3 sits well inside level 2 and is not.  When level 2 is
made again it has to rebuild the flux register on its interface with level 3, which was built from
its first grids, and fill its own ghost cells, which the second tagging pass would otherwise fill
from a level 1 whose ghost cells are still empty
(`erf-model/ERF#4988 <https://github.com/erf-model/ERF/issues/4988>`_).  The test requires the run
log to show that second pass (level 2 made from scratch twice, level 3 once) and the uniform flow to
stay uniform on every level over three steps (``plt00000`` against ``plt00003``).  A register left
on the old grids stops the first step with an assertion in ``getAdvFluxReg``; without the ghost
fill the initial state is several m/s from uniform and the multigrid pressure solve fails in the
second step.

Test Location: `Tests/test_files/TwoWay_FourLevels_PartialDepth`_

.. _`Tests/test_files/TwoWay_FourLevels_PartialDepth`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TwoWay_FourLevels_PartialDepth

Problem Location: ``Exec/CanonicalTests/ABL``

Poiseuille Flow (x-direction)
-----------------------------

This tests Poiseuille flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  We initialize the solution with the steady parabolic
profile :math:`U = (1-z^2,0,0)` in the domain which runs from -1. to 1. in z.  The viscosity is
specified to be 0.1 and the imposed pressure gradient is :math:`Gp = (-0.2,0,0)`.

Test Location: `Tests/test_files/PoiseuilleFlow_x`_

.. _`Tests/test_files/PoiseuilleFlow_x`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/PoiseuilleFlow_x

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Poiseuille Flow (y-direction)
-----------------------------

This tests Poiseuille flow in a channel.  The domain is periodic in the x- and y-directions, and has
NoSlipWall bc's on the low-z and high-z faces.  We initialize the solution with the steady parabolic
profile :math:`U = (0,1-z^2,0)` in the domain which runs from -1. to 1. in z.  The viscosity is
specified to be 0.1 and the imposed pressure gradient is :math:`Gp = (0,-0.2,0)`.

Test Location: `Tests/test_files/PoiseuilleFlow_y`_

.. _`Tests/test_files/PoiseuilleFlow_y`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/PoiseuilleFlow_y

Problem Location: ``Exec/RegTests/Couette_Poiseuille``

Nonlinear Density Current
---------------------------
The density current problem tests the effects of gravity and the behavior at a slip wall.

See :ref:`sec:Verification` for more information.

Test Location: `Tests/test_files/DensityCurrent`_

.. _`Tests/test_files/DensityCurrent`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/DensityCurrent

Problem Location: ``Exec/CanonicalTests/DensityCurrent``

.. _`Exec/CanonicalTests/DensityCurrent`: https://github.com/erf-model/ERF/tree/development/Exec/CanonicalTests/DensityCurrent

Canonical RANS
---------------------------
Five cases exercise the one-equation :math:`k` RANS closure (see :ref:`RANS`)
on flat ground (neutral, stable and convective boundary layers) and on
terrain-fitted meshes (a 2D ridge and a 3D hill), each for 40 steps. Every
entry then runs the case's Python check script, which reads the plotfile
with a standard-library AMReX reader, averages or samples the fields, and
compares numbers against stated targets with tolerances: wall distance
against the exact distance to the terrain, length scale against its bounds,
the wall value of :math:`k` against :math:`u_*^2 / (c_\mu^0)^2`, dissipation
against AL01 Eq. 19, and, in the longer physics runs documented in each
case's README, the log law, GABLS1 depths and jets, the convective heat
budget and the hill-top speed-up. The script's exit code is the verdict; a
clean exit alone never passes a test. The ``_Poisson`` variants run the
terrain cases with the Poisson wall distance instead of the terrain height.

Test names: ``RANS_Neutral_ABL_Flat`` (and ``_Implicit``, the same deck at
dt = 10 s with the implicit column solve of momentum, theta and KE),
``RANS_Stable_ABL_Flat``, ``RANS_Convective_ABL_Flat``,
``RANS_Neutral_Hill_2D`` (and ``_Poisson``),
``RANS_Flat_Fitted_2D`` (and ``_Poisson``), ``RANS_Neutral_Hill_3D`` (and
``_Poisson``); label ``rans``. ``RANS_WallDist_RaisedBase`` and
``RANS_WallDist_RaisedBase_StretchedZSplit`` run the neutral flat case for one
step with the bottom at 300 m, on a constant-dz mesh and on a stretched mesh
whose boxes are split in z, and check that the wall distance is the height
above the bottom wall. ``RANS_Neutral_Hill_2D_Realizability`` runs the
ridge twice, without and with the realizability cap of the closure
(``erf.rans_realizability``), and pins the capped viscosity and diffusivity
to their closed form cell by cell (``check_realizability.py``). The flat cases run with the MLMG projection
(``erf.use_fft=false``); the terrain-fitted cases need the FFT-preconditioned
projection and are registered only when the build enables FFT
(``ERF_ENABLE_FFT``).

A sixth case, ``Timestep_Limits``, measures the largest stable time step of
the vertical eddy diffusion on a neutral 4 x 4 x 200 column (dx = 800 m,
dz = 5 m) for the :math:`k` closure, Deardorff and MRF under explicit
anelastic, implicit anelastic (``erf.anelastic_type = MidPoint``) and implicit
compressible integration. Its
driver spins each closure up for 1 h, restarts from the checkpoint over a
ladder of time steps from 0.125 s to 1024 s, and checks that the explicit
step lies between 0.5 and 2.5 times :math:`\Delta z^2 / (2 K)` and that both
implicit integrators reach at least eight times that step. Test names:
``RANS_Timestep_Limits_kEqn``, ``RANS_Timestep_Limits_Deardorff``,
``RANS_Timestep_Limits_MRF``; labels ``rans`` and ``dt_sweep``, not
``regression``, since each entry makes about 30 short ERF runs.

``RANS_Checks_SelfTest`` tests the check scripts' own verdict logic rather
than any physics: it states, for each kind of comparison the shared
``rans_checks.py`` offers, what the check must decide for values inside and
just outside the stated tolerance or band, and fails when a check disagrees.
It also calls ``check_implicit_explicit_ke.py`` with malformed arguments (a
missing or non-numeric ``--tol``, too few plotfiles), each of which must print
the usage and exit with status 2 rather than fail with a traceback.
It runs no ERF executable; labels ``rans`` and ``unit``. It is registered
only when CMake finds a Python 3 interpreter, so a configuration without
one simply does not have the test rather than failing the unit stage.

Problem Location: `Exec/CanonicalTests/Canonical_RANS`_

.. _`Exec/CanonicalTests/Canonical_RANS`: https://github.com/erf-model/ERF/tree/development/Exec/CanonicalTests/Canonical_RANS

Restart parity
--------------
``MoistBubble_Kessler_Restart`` (MPI builds, not Windows) runs the moist bubble
deck with Kessler rain (``erf.moisture_model=Kessler``, the rain fields in the
plotfile) straight to step 8,
again to a checkpoint at step 4, and from that checkpoint to step 8, and
requires the two plotfiles at step 8 to be identical (``Tests/RunRestartParity.cmake``,
no gold file; label ``restart-parity``). Every run has a time limit of its own,
so a restart whose first step never finishes fails with a message. Until
September 2026 the restart path handed the microphysics its minimum cell
height only on terrain-fitted meshes; on a constant-dz mesh the sedimentation
substep count of the first restarted step was computed from an uninitialised
value and the step never finished. Only the schemes that size their
sedimentation substeps from that height are affected, namely Kessler
(``ERF_Kessler.cpp``) and SAM (``ERF_PrecipFall.cpp``, ``ERF_IceFall.cpp``);
Morrison, WSM6 and WDM6 store the minimum cell height but never read it.

Test Location: `Tests/test_files/MoistBubble_Kessler_Restart`_

.. _`Tests/test_files/MoistBubble_Kessler_Restart`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/MoistBubble_Kessler_Restart

``IBSEB_Cube_Restart``, ``IBSEB_RefinedLevels_Restart``,
``ImmersedTerrain_Hill_Restart`` and ``ImmersedTerrain_Hill_TwoLevel_Restart``
(MPI builds, not Windows) do the same for immersed forcing: the
``IBSEB_Cube`` deck through a checkpoint at step 17 to step 40, with the
velocities added to its plotfile; the two-level ``IBSEB_RefinedLevels`` deck
through step 7 to step 20; and the ``TerrainHill`` deck with
``erf.terrain_type = ImmersedForcing`` through step 7 to step 20, on one level
and on the deck's two. All but one compare with zero tolerance.
``IBSEB_RefinedLevels_Restart`` compares to 1e-8 relative: the restart leg
writes a plotfile at the restart step and the straight leg does not, and on two
levels writing a plotfile changes the solution at round-off (erf-model/ERF#4224;
5e-15 relative in theta without buildings, 1.7e-10 relative in w in this deck by
step 20); with plotfiles at the same steps in every leg that restart is
bit-exact too.

A restart rebuilds the immersed blanking (``terrain_IB_mask``) rather than
reading it from the checkpoint, and ``erf.ibseb`` builds its faces from it.
Until October 2026 the restart path built it without clearing the almost-fluid
cells (solid fraction below ``eb2.small_volfrac``) as a fresh start does, so the
restarted run applied the wall law in cells the straight run leaves alone: 0.2
m/s in u on one level and 0.85 m/s on the refined level of the hill, and 6e-5
m/s in u and 8e-6 K in the face skin temperatures of the cube (the faces
themselves were the same; they take the cells with a blanking of at least 0.5).
A fresh start, a regrid and a restart now build the blanking with the same
function, ``ERF::make_terrain_blanking``.

Test Location: `Tests/test_files/IBSEB_Cube`_, `Tests/test_files/IBSEB_RefinedLevels`_,
`Tests/test_files/TerrainHill`_

.. _`Tests/test_files/IBSEB_Cube`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IBSEB_Cube

.. _`Tests/test_files/IBSEB_RefinedLevels`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/IBSEB_RefinedLevels

.. _`Tests/test_files/TerrainHill`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TerrainHill

Closure box, rank and tiling parity
-----------------------------------
The ``Closure_BoxParity_*`` tests (MPI builds, not Windows; label ``box-parity``)
run the unstable, perturbed ABL deck of ``ABL_MRF_Tiling`` twice: on one box, on
one rank, without tiling, and on four 16 x 16 x 32 boxes on two ranks with 8 x 8
tiles. The plotfiles after 10 steps must agree to a relative tolerance of 1e-9
(``Tests/RunBoxParity.cmake``, no gold file). The entries choose the physics on
the command line: the Deardorff closure, once with ``erf.vert_implicit = false``
and once with the implicit vertical solve that ERF uses by default; the k-eqn
closure with its PBL-height length cap; the MYNN25, MYNNEDMF, MYJ and native
SHOC PBL schemes; Kessler microphysics on a moist sounding; and Smagorinsky on a
stretched mesh whose levels are chosen so that they sum to the top of the domain.
With the FFT build, two more run the anelastic MidPoint integrator with the
Deardorff closure and with Kessler microphysics.
Until September 2026 the anelastic integrator copied the projected momentum
into the fluxes of the slow scalars tile by tile inside the loop that advects
them, so the turbulent kinetic energy, moisture and passive scalars of anelastic
runs depended on the tile size. The boxes are never split in z, so the column
solves apply. The moist sounding is supersaturated below 150 m so that Kessler
condenses, autoconverts and sediments within the ten steps of the run; otherwise
``qc`` and ``qp`` would be compared as zero against zero. MYNNEDMF computed its
diffusivities on a box grown by one cell in the vertical, so its vertical-derivative
stencil reached two cells outside the domain; it now uses the valid box, as MYNN25
does. The ghost values it computed were discarded in any case, since
``ComputeTurbulentViscosity`` refills every eddy-viscosity ghost cell after the
scheme returns, and dropping them leaves the answer bit for bit unchanged.

Test Location: `Tests/test_files/Closure_BoxParity`_

.. _`Tests/test_files/Closure_BoxParity`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/Closure_BoxParity

Conservation across coarse/fine boundaries
------------------------------------------
The ``Conservation_*`` tests (label ``conservation``, no gold file) run a two-level deck with
two-way coupling in a closed domain: slip walls in z, periodic in x and y. They require the
composite integral of a scalar to be the same at the start and the end of the run
(``Tests/RunConservation.cmake``). The integral is the one ERF prints every step with
``erf.sum_interval = 1`` (``RHO SCALAR SL/ML`` or ``RHO QTOTAL SL/ML``, see
``erf.sum_interval`` in :ref:`Inputs <examples-of-usage-9>`). It weights each cell by
:math:`\det J/(m_x m_y)` and masks the covered cells, so it is the quantity the discretization
conserves on any mesh and with any refinement ratio. The two values must agree to 12
significant digits in double precision and to 5 in single precision.

That holds only if the reflux at the coarse/fine faces includes the diffusive fluxes, both the
explicit ones and the implicit part of the vertical ones (erf-model/ERF#4323). Before that fix
every one of these tests failed: the moisture integral changed by about 1e-3 relative, and the
scalar integral by 1e-4 to 3e-4 (2e-8 with Smagorinsky diffusion alone).

The four ``Conservation_MoistDiffusion_*`` tests run 100 steps of the ``MoistDiffusion_ImplicitCF``
deck, whose patch has a coarse/fine face normal to z, and check the total moisture.
``Implicit``, ``ImplicitStretched`` and ``ImplicitTerrain`` diffuse it with the implicit vertical
solve in every RK stage, on a flat mesh, a stretched mesh (``erf.initial_dz = 0.4``) and a
terrain-fitted one (``erf.terrain_type = StaticFittedMesh``). ``Explicit`` diffuses it
explicitly (``erf.vert_implicit = false``, ``erf.alpha_C = 0.4``).

The ``Conservation_ScalarDiffusion_*`` and ``Conservation_ScalarAdvection_*`` tests run the
``ScalarDiffusion_Reflux`` deck: a scalar blob diffusing for 50 steps through a patch over the
middle half of the domain in x and y and the lower half in z, so through faces normal to all
three directions. ``Flat`` runs it as it stands. ``Terrain`` uses a terrain-fitted mesh over flat
terrain and ``Hill`` one over a hill (a radial Witch of Agnesi, 0.25 high, half-width 0.15),
``Stretched`` a stretched mesh (``erf.initial_dz = 0.025``), ``MapFactor`` map factors
(``erf.test_mapfactor = true``), and ``Ratio221`` 2 x 2 x 1 refinement. ``Anelastic`` uses the
anelastic MidPoint integrator, which refluxes its second RK stage rather than the third.
``AnelasticRK2`` uses the anelastic RK2 integrator, whose update averages its two stages, so it
refluxes half the fluxes of each; ``Conservation_ScalarAdvection_AnelasticRK2`` runs it with the
scalar advected (``prob.U_0 = 10``, ``prob.V_0 = 5``) and not diffused. Until erf-model/ERF#4331
was fixed the RK2 integrator refluxed its second stage alone, at full weight, and both RK2 tests
failed: the scalar integral changed by 2.6e-6 relative with diffusion and 1.4e-5 with advection.
``Smagorinsky`` advects the scalar with a sheared wind and diffuses it with Smagorinsky diffusion
alone.

Until erf-model/ERF#4330 was fixed the hill test failed even on one level: the scalar diffused
through the bottom wall where the terrain slopes (5.9e-5 relative in this run).

A Deardorff or k-equation TKE always dissipates, so the implicit diffusion of TKE is not tested
here. It goes through the same functions as that of moisture.

EB runs do not reflux diffusive fluxes, and ERF warns when two-way coupling is used with EB and
diffusion.

Test Location: `Tests/test_files/MoistDiffusion_ImplicitCF`_, `Tests/test_files/ScalarDiffusion_Reflux`_

.. _`Tests/test_files/ScalarDiffusion_Reflux`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/ScalarDiffusion_Reflux

Terrain Poisson operator at Neumann faces
-----------------------------------------
The ``TerrainPoisson_*`` tests (MPI builds, not Windows) check the anelastic projection on a
terrain-fitted mesh where the terrain slopes at a Neumann face of the region being solved
(:ref:`subsec:TerrainNeumannFaces`). The deck is a 100 m hill on 32 x 32 x 16 cells with one
refined level (ratio 2 2 1) whose four coarse/fine faces lie on the hill's flanks; run on one
level inside slip walls, the hill's slopes reach the walls instead. ERF prints the divergence
before and after every solve (``erf.mg_v = 1``), and ``Tests/check_terrain_poisson_divergence.py``
requires each solve on the checked level to leave no more than the constant that a singular
solve cannot remove, within the solver tolerance. ``TerrainPoisson_TwoLevelHill`` checks the refined level and
``TerrainPoisson_SlopingWalls`` the walled level: each leaves at most 1e-9, where the operator
before erf-model/ERF#4279 (no zero-flux faces; development at 905623352) left up to 1.6e-2 and
7.6e-4.
``TerrainPoisson_TwoPatches`` refines two separate patches on the flanks, so that level 1 is
solved as two regions (development stopped there with a segmentation fault).
``TerrainPoisson_MapFactors`` and ``TerrainPoisson_MapFactors_Walls`` run the two decks with
``erf.test_mapfactor`` (map factors 0.5 and 0.25), where the projection used to leave 75 % of
the divergence after every solve.
``TerrainPoisson_Hill_BoxParity`` (one box on one rank against split boxes) and
``TerrainPoisson_Hill_Restart`` check the decomposition and a restart;
``TerrainPoisson_DivergenceChecker_SelfTest`` feeds the checker made-up logs on both sides of
its limit. These runs need the FFT build; the self-test does not.

The same checks run with ``erf.terrain_poisson_solver = mlmg`` and ``gmres_mlmg``
(:ref:`subsec:TerrainMLMG`), which need no FFT and so run in every MPI build:
``TerrainPoisson_TwoLevelHill_{mlmg,gmres_mlmg}``, ``TerrainPoisson_SlopingWalls_{mlmg,gmres_mlmg}``,
``TerrainPoisson_TwoPatches_mlmg``, ``TerrainPoisson_MapFactors_mlmg``,
``TerrainPoisson_OutflowFace_{mlmg,gmres_mlmg}`` (an Outflow face, so a non-singular solve),
``TerrainPoisson_OneCellStrip_{mlmg,gmres_mlmg}`` (one cell wide between a wall and an Outflow
face over sloping terrain) and ``TerrainPoisson_PeriodicApart_mlmg`` (two patches at the two
ends of a periodic direction that do not face each other) (at a solver
tolerance of 1e-10, leaving at most 1.2e-11 on the checked level);
``TerrainPoisson_Hill_BoxParity_MLMG`` and ``TerrainPoisson_Hill_Restart_MLMG``; and three start-up
or first-solve aborts (an unknown solver, a refined region that is not a rectangle, refined
patches meeting across a periodic boundary), and in double precision
``TerrainPoisson_Abort_MLMGNotConverged`` (MLMG stops with a message naming the inputs to
change). In FFT builds ``TerrainPoisson_Hill_SolverAgreement``,
``TerrainPoisson_SlopingWalls_SolverAgreement`` and ``TerrainPoisson_OutflowFace_SolverAgreement``
compare FFT-GMRES on one box with MLMG on split boxes, to 1e-8.

Test Location: `Tests/test_files/TerrainPoisson_Hill`_

.. _`Tests/test_files/TerrainPoisson_Hill`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/TerrainPoisson_Hill

Station time series
-------------------
``StationSampling_BoxParity`` and ``StationSampling_Restart`` cover the station
time series written by ``erf.station_names`` (see :ref:`sec:Inputs`). A station
value is an interpolation from whichever level and whichever box happens to
cover the point, so the two things most likely to break it are a change of
decomposition and a restart, and both are checked against the run that does it
in one piece. Beyond the plotfile comparison every parity test makes, each
compares ``Output_Stations/Center.dat`` line by line, to the ten significant
digits the series prints rather than the six a data log prints
(``DATALOG_SIGDIGITS`` in ``Tests/RunBoxParity.cmake`` and
``Tests/RunRestartParity.cmake``). ``Center.dat`` is the series compared because
it is the one that varies; the stations in the still air away from the bubble
would compare a constant against a constant. The restart comparison strips the
comment lines first, since the restarted run marks the seam with a comment the
straight run does not have.

The deck is the Straka density current refined over the lower middle of the
domain, with four stations chosen so that the run touches every path the sampler
has: ``Center``, two locations inside the refined region with two heights each,
so the values come from level 1 and the vertical interpolation runs; ``Edge``,
inside the outer half cell of the non-periodic ``x`` boundary, where the
horizontal stencil collapses onto the edge cell; ``Wrap``, inside the outer half
cell of the periodic ``y`` boundary, where the stencil reaches across the
periodic image; and ``Surface``, a 2D diagnostic, which has no height and is
filled by the 2D plotfile path rather than the 3D one. The refined box stops
halfway up the domain, so the deck also pins down the level test: a level
supplies a station when it covers the column from the bottom of the domain up
through the cells the vertical interpolation reads, not when it covers the whole
column, and with ``erf.v = 1`` the sampler prints the level it chose for each
station. The deck lowers ``erf.station_buffer_steps`` to 2, well below its
default of 100, so that a ten-step run exercises the flush path and, on the
restart, the header check that fires with the first flush of the restarted run.

Test Location: `Tests/test_files/StationSampling`_

.. _`Tests/test_files/StationSampling`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/StationSampling

Station output does not change the answer
-----------------------------------------
The two ``StationSampling_AnswerParity*`` tests (label ``option-parity``) hold
the sampler to the claim made in :ref:`sec:Inputs`, that turning station output
on does not change the solution. Each runs one deck twice, once with the
stations off and once with them on, and requires the plotfile to be identical
**bit for bit** -- ``--rel_tol 0 --abs_tol 0``, not the tolerances the gold-file
tests use, because a diagnostic that moves the answer at all is a bug rather
than a tolerance question (``Tests/RunOptionParity.cmake``, no gold file). Both
legs run on the same number of ranks with the same decomposition, so anything
that survives is the sampler's own doing. Each names a file the "on" leg must
write and the "off" leg must not, so a misspelled option cannot pass as
agreement, and the harness refuses two legs given the same options.

The claim is not free, which is why it is tested. The sampler asks
``BuildPlot3DScratch`` not to average the microphysics state down
(``sync_solution = false``), since that call modifies the coarse solution. What
it still does at every sampled step is fillpatch the state on every level up to
the highest one a station is on, re-point the ``qmoist`` pointers on every
level, and fill the requested variables over whole levels. Two decks cover the
paths that could break:

* ``StationSampling_AnswerParity`` on the ``StationSampling`` deck -- two
  levels, dry. The one of the two whose station resolves to level 1, so it is
  the case that exercises ``FillPatchFineLevel``.
* ``StationSampling_AnswerParity_MOST`` on ``ABL_MOST`` -- the surface layer.
  ``u_star`` and ``t_star`` are 2D diagnostics of the MOST path, so the "on" leg
  reads what the surface layer computed as well as the 3D state.

Two gaps are left open. The first is the configuration the
``sync_solution = false`` argument exists for: Lagrangian microphysics on two
levels with ``CouplingType::TwoWay``, where ``BuildPlot3DScratch`` would
otherwise average the microphysics state down onto the coarse solution. No
answer-parity test runs it, so that argument is held by reading rather than by
measurement.

The second is a run driven by time-dependent lateral boundary data, the
remaining case where an extra fill at ``t_new`` could in principle matter.
There is no ``nc_bdy_file`` fixture under ``Tests/test_files``, and the decks
that read one
(``Exec/RegTests/WPS_Test``, ``Exec/RegTests/MetGrid``, the Katrina inputs under
``Exec/CanonicalTests/Hurricanes``) need NetCDF input that CI does not have. The
argument that it is safe is that the boundary path reaches
``ReadBndryPlanes::interp_in_time``, which memoizes on the requested time and is
otherwise a pure function of it, so a second fill at ``t_new`` re-derives what
the step already wrote rather than consuming a read. That is an argument, not a
measurement.

Ekman Spiral
---------------------------
The Ekman spiral problem tests the computation of the stress term internally and at no-slip walls, as well as Coriolis and geostrophic forcing.

See :ref:`sec:Verification` for more information.

Test Location: `Tests/test_files/EkmanSpiral`_

.. _`Tests/test_files/EkmanSpiral`: https://github.com/erf-model/ERF/tree/development/Tests/test_files/EkmanSpiral

Problem Location: `Exec/CanonicalTests/EkmanSpiral`_

.. _`Exec/CanonicalTests/EkmanSpiral`: https://github.com/erf-model/ERF/tree/development/Exec/CanonicalTests/EkmanSpiral

Fire and dust smoke tests
-------------------------
Every fire suite under ``Exec/RegTests`` (``FireAccelerationClock``, ``FireBurnout``,
``FireCustomFuel``, ``FireDirectionalShape``, ``FireEmcModel``,
``FireExposure``, ``FireFbp``,
``FireFluxPartition``, ``FireHeatPlacement``, ``FireHybridObstacles``,
``FireLevelSetEllipse``, ``FireLiveMoisture``, ``FireNearWall``,
``FirePerimeterIgnition``, ``FirePrecipSource``, ``FireRestart``,
``FireRosComparison``, ``FireScottBurgan``, ``FireStickMoisture``,
``FireStructureIgnition``, ``FireWindSampling``,
``FarsiteDefault`` and ``LevelSetPropagation``) registers one of its decks as
a CTest smoke test carrying the ``fire`` and ``regression`` labels; the dust
module is covered by the ``FireRestart`` dust deck when ``ERF_ENABLE_DUST`` is
on. Each test copies the suite directory, runs the deck for 40 steps on the
regression rank count, and passes when the run exits cleanly and writes the
fire plotfile of its last step. There are no gold files: the physics checks of
a suite live in the ``run_*.sh`` script beside its decks, which runs every
variant to its stop time and tabulates the result, and is too long for CI.

.. code-block:: bash

   ctest --test-dir build -L fire        # or -R Fire

The 20-cell decks of ``FireRestart`` and ``FireRosComparison`` run on one rank:
the fire module requires every box edge to divide by ``erf.fire.grid_ratio``,
and a 20-cell domain has no two-rank decomposition that does.

``FireNoSurfaceLayer_abort`` reruns the ``FireRestart`` level-set deck with
``zlo.type=SlipWall`` for one step and passes when the run stops at start-up
with the fire module's message that it requires a surface layer at the bottom
boundary. Without that check the run crashed in the first step.

``FireFuelMapSize_abort`` reruns the ``FireScottBurgan`` map deck with
``erf.fire.grid_ratio=2``, which halves the fire grid under its 256 x 128 fuel
map, and passes when the run stops at start-up with the message that the map
must have the fire grid's size. ``FireScottBurgan_map_rows`` (MPI builds, not
Windows) runs the same deck to its step-0 fire plotfile, extracts the
``fire_fuel_load`` profile along x = 100 m with ``amrex_fextract``, and requires
the TL3 load (1.2329 kg/m²) on the northernmost fire cell and none on the
southernmost: the map's first data row lies in its TL3 band and its last in the
NB8 water. Until 2026-09-11 the reader put the first data row on the south edge,
which fails both checks.

``FireCustomFuel_uniform`` and ``FireCustomFuel_map`` run the deck-defined
fuel models of :ref:`sec:ROS_CustomFuel`: a fuel model written out in SI in the
deck, uniform and from a raster that mixes it with the Scott-Burgan 40, with
``FireCustomFuel_map_altid`` (the same map with another ``fuel_model_id``) and
``FireCustomFuel_nonburnable`` (an undeclared code held non-burnable). Seven
abort tests cover the validation, each passing only when the run stops at
start-up with the message naming its input: ``FireCustomFuelBadCode_abort`` (a
code outside 1000-1015), ``FireCustomFuelMissing_abort`` (a block without its
surface-area-to-volume ratio), ``FireCustomFuelBadDepth_abort`` (a bed depth
under the 0.01 m floor, where the Balbi models return zero spread without a
word), ``FireCustomFuelBadHeat_abort`` (a heat content left in BTU/lb),
``FireCustomFuelBurnout_abort`` (``burnout_model = sfire`` with no burn time,
which would otherwise fall to Anderson model 1's 7 s) and
``FireCustomFuelUndeclared_abort`` (a raster code no block defines, which would
otherwise burn as grass) and ``FireCustomFuelUniformCode_abort`` (a custom code
as the uniform ``fuel_model_id`` without its block). ``run_custom_fuel.sh``
adds the identity, per-cell load, spread-contrast and box-parity checks that
are too long for CI.

Start-up checks added by the October 2026 fire and dust audit each have an
abort test on the ``FireRestart`` decks, passing only when the run stops with
the message that names the input: ``FireBalbiMaxIter_abort``
(``balbi.max_iter = 0``, which returned 15 m/s everywhere),
``FireFuelModelId_abort`` (a code outside the fuel set, which burned as model
1), ``FireAccelTauWind_abort`` (a zero wind-lag time constant, a division by
zero), ``FireStickKeyNoStick_abort`` and ``FireSuppressionKeyNoEnable_abort``
(keys given without the switch that reads them), ``FireMrfExcessNoFlux_abort``
(the MRF fire thermal excess without an injecting fire),
``FireSourceModeConflict_abort`` (the default ``source_mode = overwrite`` with
Rayleigh damping of theta, which it would discard), ``FireEngineUnknown_abort``
(an ``erf.fire.engine`` that is not an engine), ``FireRestartRegridLevel0_abort``
and ``FireRestartMoreRanks_abort`` (a fire restart that re-makes the level-0
grids, which tripped a grid-ratio or VisMF assertion part-way through),
``FireBoxRatio_abort``, ``FireBoxRatio5_abort`` and ``DustBoxRatio_abort``
(boxes whose x,y lengths the grid ratio does not divide: 20 cells with
``amr.max_grid_size = 8`` chop into 7 + 7 + 6; the advice is a blocking factor
for the ratio 4 and a ``max_grid_size`` for 5, which no AMReX blocking factor
can be a multiple of),
``DustRoadFileMissing_abort`` (a missing road file, which left every rank but
the IO rank waiting in a broadcast), ``DustTransportBins_abort`` (separately
transported bins, which the single dust scalar cannot hold) and
``FireDustWindZref_abort`` (a fire-wind reference height below the roughness
length). ``FireMrfThermalExcess`` runs the MRF fire thermal excess on the
coupled ``FireRestart`` deck, and ``FireBadRosModel_abort``,
``FireBadCoupling_abort``, ``DustBadBins_abort`` and
``DustZrefMismatch_abort`` check the selector and dust start-up messages.

``FireDustGTests_FpeTraps`` (label ``unit``) runs the fire and dust gtests with
``amrex.fpe_trap_invalid``, ``fpe_trap_zero`` and ``fpe_trap_overflow`` armed.
At -O2 and above clang evaluates the unselected arm of a guarded division,
log or square root, so a 0/0 the code never uses still raises the flag and
kills the run; the plain unit run never arms the traps. Before the audit the
BEHAVE gtests died here on the live-fuel weights of a fuel without live load.
The ``FireModelReferences`` gtests check the fire models against their
sources (the Anderson 1982 fuel table, Rothermel's live heating number, the FBP
high-wind ISI) and the fixed defects, and the ``DustColumn`` gtests the dust
settling, deposition and per-bin emission on a single column with a known
answer.

``FireSuppression_<scenario>_levelset`` and ``FireSuppression_<scenario>_farsite``
run the ``FireSuppression`` decks (``line_early``, ``line_late``,
``drop_hold``, ``drop_slow``, ``hold``, ``burnout``) for 40 steps on each
propagation path and check the last fire plotfile and the suppression log
with ``check_suppression.py``: the line built in time stops the head, the
late line is overrun, the ``ros_factor = 0`` drop holds until its expiry
and the head crosses afterwards, the ``0.3`` drop slows the head to the
expected distance, the low flame limit fails on the hot side of a rate
gradient and holds on the other, and the burnout fires the strip along the
line. ``FireSuppression_bad_line_abort``, ``FireSuppression_duplicate_id_abort``
and ``FireSuppression_no_file_abort`` pass when the start-up read stops on a
malformed line, a duplicate id and a missing file name. On MPI builds (not
Windows) ``FireSuppression_poll_levelset``, ``FireSuppression_poll_farsite``
and ``FireSuppression_poll_2ranks`` run ``run_poll.sh``, which starts the
run on an empty action file and appends the line while the run polls, and
``FireSuppression_restart_levelset`` and ``FireSuppression_restart_farsite``
run ``run_restart.sh``, which restarts with a line under construction and
requires the straight run's fire plotfile in every field.

``FireRestart_coupled`` (MPI builds, not Windows) runs ``run_coupled_restart.sh``
in ``FireRestart`` on nine boxes over two ranks: the coupled deck with lagged
coupling and Kessler moisture straight to step 40, to step 23 with a
checkpoint, and restarted from it. The atmosphere plotfile (theta and the water
vapour included) and the fire plotfile at step 40 must equal the straight run's
at zero tolerance, and the first restarted step must inject the straight run's
nonzero sensible flux. The lagged sensible and latent fluxes are held by the
coupling layer and saved in the checkpoint; a restart that did not read them
back would inject no fire heat or vapour in its first step. A fourth run without
fire feedback must differ from the straight run in theta and the water vapour,
so the comparison can see both fluxes.

``FirePrecipSource`` (MPI builds, not Windows) runs ``run_precip.sh`` on one
rank: six 40-step runs of a passive grass fire under Kessler rain from a cold
column of air, with the rain that wets the dead fuel taken from nowhere (the
historical deck), from the uniform ``erf.fire.precip_rate_mm_hr``, and from
the atmosphere's rain per column (``erf.fire.precip_source = atmosphere``),
the last also to a checkpoint and restarted from it, and with the fire grid on
part of the domain (``erf.fire.region``). ``check_precip.py``
requires the atmosphere's rain to raise the 1-hour moisture under the raining
columns only and the uniform rate everywhere, the fire-grid rate
``fire_precip_mm_hr`` to equal the change of ``rain_accum`` over the last step
times 3600 / dt on every fire cell, the checkpoint to carry the accumulation
snapshot, the restart to reproduce the straight run exactly, and the fire grid on
part of the domain to see the same rain and moisture as the whole one.
``FirePrecipSource_norain_abort``, ``FirePrecipSource_static_abort`` and
``FirePrecipSource_two_sources_abort`` pass when the atmosphere source stops
at start-up under ``Kessler_NoRain``, with static moisture, and with a uniform
rate set as well.

``FireBoundaryGuard_warn`` and ``FireBoundaryGuard_far`` run the two
``FireBoundaryGuard`` decks for 40 steps and check the statistics CSV and the
log with ``check_guard.py``; ``FireBoundaryGuard_abort`` passes when the deck
whose ignition overlaps a wall stops on its first step.

``FireAnchorLevel`` (MPI builds, not Windows) runs ``run_anchor_level.sh`` on
two ranks. It puts the fire on level 1 of a two-level deck and compares it with
the same fire on one level at level 1's resolution, which must give the same
arrival time in every fire cell and the same statistics CSV. It checks the
level-0 heat budget of an anelastic prescribed heat disc on level 1 to 0.1 %,
that level 1 averages down onto level 0 exactly, and that the
same deck with ``erf.fire.anchor_level=0`` warns and loses the heat to
average-down. It restarts the level-1 fire from its own checkpoint, which must
reproduce the fire plotfile byte for byte, and restarts it with the fire grid
moved to level 0, which must stop at start-up. It runs the heat disc again with
``erf.pbl_type=MRF`` and ``erf.pbl_mrf_fire_thermal_excess=true``, which read the
lagged fire flux on level 1 and in its ghost columns, and restarts that run at
step 10, which must reproduce the atmosphere and fire plotfiles byte for byte.
``FireAnchorLevel_above_finest_abort``, ``FireAnchorLevel_regrid_abort``,
``FireAnchorLevel_partial_height_abort``, ``FireAnchorLevel_two_patches_abort``
and, with ``ERF_ENABLE_DUST``, ``FireAnchorLevel_dust_abort`` pass when the
matching start-up check of the fire grid's level stops the run: a level above
the finest, a level that regrids, a refinement box short of the domain top, two
separate patches, and the dust layer, which runs on level 0 only.

``FireFollow`` (MPI builds, not Windows) runs ``run_follow.sh`` on two ranks: a
fire on level 0 with a level 1 that follows it (``erf.fire.refine_margin``), in
still air with a prescribed rate of spread, so that the front cannot depend on the
grids. Every arrival time must equal that of the run without level 1; at every
regrid check the refined rectangle must keep its margins from the burned cells
and it must have grown on all four sides; with ``erf.fire.refine_top_cells`` it must
stop at that height; both levels must be warmed; and a restart must reproduce
the fire and atmosphere plotfiles byte for byte. A fire lit at 20 s, with no level 1
before it, must burn as in the run without level 1. ``FireFollow_region_restart``
restarts a fire grid on part of level 0 (``erf.fire.region``), written on 4 ranks, on 4, 2
and 6 ranks, and requires every field of the straight run. ``FireFollow_finer_wind`` runs a
sheared wind with level 1 refined in height too, so that the two levels have different winds
at their lowest centres: the fire's reference wind must be level 1's inside its box and level
0's outside, also with each level's own roughness map and a fire grid on part of level 0.
``FireFollow_*_abort`` pass when an input with which level 1 could not follow the fire, or the
fire not use its wind or the rain, stops the run at start-up (``FireFollow_indicator_abort``:
at the first regrid).

``FireStructureIgnition`` (MPI builds, not Windows) runs
``run_structure_ignition.sh`` on one rank: a grass fire lit against the wall
of a house, with a second house 20 m downwind and a third 90 m further, for
40 steps with structure ignition off and on, in a radiation-only variant and
restarted from step 20 (:ref:`sec:WUIStructureIgnition`). It requires the
first house to ignite from the heat load at its wall, a second house to
ignite later (from the first's radiation alone in the radiation-only variant,
where the front never reaches its wall band and the third house stays
unignited), the first house to release its peak flux and burn out with zero
release after, the plotfile state to agree with the CSV, the incident flux of
the step-10 plotfile to equal the point-source sum recomputed in the checker,
the restart to reproduce the last CSV rows, and the same checker to fail on
the ignition-off run, whose CSV has no state column.
``FireStructureIgnition_no_exposure_abort``,
``FireStructureIgnition_curve_abort`` and ``FireStructureIgnition_decay_abort``
pass when the run stops at start-up without the exposure accumulators the rule
reads, with a burn curve whose growth phase alone would release more than
(1 - ``decay_fraction``) of the fuel load, and with ``decay_fraction`` = 1.

PBL start-up check
------------------
``ABL_MRF_ZSplit_abort`` reruns the ``ABL_MRF_Tiling`` deck on one rank with
``amr.max_grid_size_z=16``, which splits its 32-cell columns in two, and passes
when the run stops before the first step with the message that MRF needs every
box to span the vertical domain. Without that check the run failed a bare
assert in the MRF kernel in the first step. The column schemes MYJ, MYNN25,
MYNNEDMF, YSU, YSUNew and MRF share the check.

Stacked-box start-up check
--------------------------
Three tests rerun the ``ABL_MRF_Tiling`` deck without a PBL scheme (Smagorinsky)
and with ``amr.max_grid_size_z=16``, which stacks two boxes in every column, and
pass when the run stops before the first step with the matching message:

- ``ABL_ZSplit_ImplicitSubstep_abort``: slip-wall bottom and the default implicit
  substepping. Without the check the run blew up by the third step.
- ``ABL_ZSplit_ImplicitDiffusion_abort``: slip-wall bottom and
  ``erf.substepping_type=None``, leaving the implicit vertical diffusion.


On fine levels, whose boxes come from clustering, ERF joins boxes stacked in z
into whole columns instead of stopping (at the regrid and at start-up). The
parity runs that covered the join (a dry 2D bubble with level 1 split in z
against level 1 left whole, with and without the implicit substep, and the
``Terrain2Lev_STF_interp`` deck) used a ``SPLIT fine_z`` mode of the fork's
tiling-parity script, which the September 2026 development merge replaced with
upstream's script; they are to be re-registered on upstream's box-parity harness.
