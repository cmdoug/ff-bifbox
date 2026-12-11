<!-- TOP -->
<a name="readme-top"></a>

<!-- PROJECT LOGO -->
<br />
<div align="center">
  <a href="https://github.com/cmdoug/ff-bifbox">
    <img src="../logo.svg" alt="Logo" width="400" height="100">
  </a>

  <p align="center">
    A bifurcation analysis toolbox built for FreeFEM.
    <br />
    <a href="https://github.com/cmdoug/ff-bifbox/issues">Report Bug</a>
    ·
    <a href="https://github.com/cmdoug/ff-bifbox/issues">Request Feature</a>
  </p>
</div>

This folder contains example implementations that reproduce selected results from the literature and demonstrate the use of `ff-bifbox`. These examples detail most major aspects of the functionality and usage of `ff-bifbox` and can also be used to provide a starting point for new `ff-bifbox` projects.

| Folder | Description | Citation |
| :--- | :--- | :--- |
| [brokof_etal_2024](./brokof_etal_2024) | stability and resolvent analysis of a 2-D reacting compressible flow in a duct with acoustic characteristic boundary conditions | Brokof, P., Douglas, C. M., & Polifke, W. (2024). The role of hydrodynamic shear in the thermoacoustic response of slit flames. _Proceedings of the Combustion Institute_, 40(1), 105362. doi:[10.1016/j.proci.2024.105362](https://doi.org/10.1016/j.proci.2024.105362). |
| [BT_problem](./BT_problem) | detection and location of a Bogdanov-Takens bifurcation in a simple reaction-diffusion system. | None. (Made-up test problem.) |
| [chakravarthy_etal_2018](./chakravarthy_etal_2018)| stability analysis of hot round jets and plumes with buoyancy effects | Chakravarthy, R. V. K., Lesshafft, L., & Huerre, P. (2018). Global stability of buoyant jets and plumes. _Journal of Fluid Mechanics_, 835, 654-673. doi:[10.1017/jfm.2017.764](https://doi.org/10.1017/jfm.2017.764). |
| [chevalier_etal_2024](./chevalier_etal_2024)| resolvent analysis of swirling jet mean flow with Spalart–Allmaras turbulence model | Chevalier, Q., Douglas, C., & Lesshafft, L. (2024). Resolvent analysis of swirling turbulent jets. _Theoretical and Computational Fluid Dynamics_. doi:[10.1007/s00162-024-00704-2](https://doi.org/10.1007/s00162-024-00704-2). |
| [douglas_2024](./douglas_2024) | analysis of various outflow boundary conditions for swirling flows | Douglas, C. M. (2024). A balanced outflow boundary condition for swirling flows. _Theoretical and Computational Fluid Dynamics_. doi:[10.1007/s00162-024-00701-5](https://doi.org/10.1007/s00162-024-00701-5). |
| [douglas_etal_2021](./douglas_etal_2021) | bifurcation analysis of an incompressible swirling circular jet with axisymmetry breaking | Douglas, C. M., Emerson, B. L., & Lieuwen, T. C. (2021). Nonlinear dynamics of fully developed swirling jets. _Journal of Fluid Mechanics_, 924, A14. doi:[10.1017/jfm.2021.615](https://doi.org/10.1017/jfm.2021.615). |
| [douglas_etal_2022](./douglas_etal_2022) | bifurcation analysis of an incompressible swirling annular jet with axisymmetry breaking | Douglas, C. M., Emerson, B. L., & Lieuwen, T. C. (2022). Dynamics and bifurcations of laminar annular swirling and non-swirling jets. _Journal of Fluid Mechanics_, 943, A35. doi:[10.1017/jfm.2022.453](https://doi.org/10.1017/jfm.2022.453). |
| [douglas_etal_2023](./douglas_etal_2023) | bifurcation analysis of an axisymmetric conical flame with axisymmetry breaking | Douglas, C. M., Polifke, W., & Lesshafft, L. (2023). Flash-back, blow-off, and symmetry breaking of premixed conical flames. _Combustion and Flame_, 258(2), 113060. doi:[10.1016/j.combustflame.2023.113060](https://doi.org/10.1016/j.combustflame.2023.113060). |
| [douglas_jolivet_2026](./douglas_jolivet_2026) | bifurcation analysis of a 3-D Brusselator, a 3-D buckling plate, and a 2-D compressible flow | Douglas, C. M., & Jolivet, P. (2026). ff-bifbox: A scalable, open-source toolbox for bifurcation analysis of nonlinear PDEs. _Computer Physics Communications_, (accepted manuscript). doi:[10.48550/arXiv.2509.18429](https://doi.org/10.48550/arXiv.2509.18429). |
| [douglas_lesshafft_2022](./douglas_lesshafft_2022) | bifurcation analysis of a confined incompressible swirling jet | Douglas, C. M. & Lesshafft, L. (2022). Confinement effects in laminar swirling jets. _Journal of Fluid Mechanics_, 945, A27. doi:[10.1017/jfm.2022.589](https://doi.org/10.1017/jfm.2022.589). |
| [fani_etal_2018](./fani_etal_2018) | bifurcation analysis of a 2-D compressible flow around a cylinder | Fani, A., Citro, V., Giannetti, F., & Auteri, F. (2018). Computation of the bluff-body sound generation by a self-consistent mean flow formulation. _Physics of Fluids_, 30(3), 036102. doi:[10.1063/1.4997536](https://doi.org/10.1063/1.4997536). |
| [FK_problem](./FK_problem) | bifurcation analysis of Frank–Kamenetskii thermal runaway in a cylindrical vessel | Zeldovich, Ya. B., Barenblatt, G. I., Librovich, V. B., & Makhviladze, G. M. _Mathematical theory of combustion and explosions_, 1985. |
| [garnaud_2012](./garnaud_2012) | resolvent analysis of an axisymmetric incompressible laminar jet | Garnaud, X. (2012). _Modes, transient dynamics and forced response of circular jets_. [Doctoral dissertation, Ecole Polytechnique], HAL ID:[tel-00740133](https://theses.hal.science/tel-00740133). |
| [marquet_larsson_2015](./marquet_larsson_2015) | bifurcation analysis of a 3-D incompressible flow around a thin rectangular prism with symmetry breaking | Marquet, O., & Larsson, M. (2015). Global wake instabilities of low aspect-ratio flat-plates. _European Journal of Mechanics - B/Fluids_, 49(B), 400-412. doi:[10.1016/j.euromechflu.2014.05.005](https://doi.org/10.1016/j.euromechflu.2014.05.005). |
| [meliga_etal_2012](./meliga_etal_2012) | weakly nonlinear analysis of an incompressible Grabowski--Berger vortex with axisymmetry breaking | Meliga, P., Gallaire, F., & Chomaz, J.-M. (2012). A weakly nonlinear mechanism for mode selection in swirling jets. _Journal of Fluid Mechanics_, 699, 216–262. doi:[10.1017/jfm.2012.93](https://doi.org/10.1017/jfm.2012.93). |
| [moreno-boza_etal_2018](./moreno-boza_etal_2018) | stability analysis of an axisymmetric non-premixed pool flame | Moreno-Boza, D., Coenen, W., Carpio, J., Sánchez, A. L., & Williams, F. A. (2018). On the critical conditions for pool-fire puffing. _Combustion and Flame_, 192, 426-438. doi:[10.1016/j.combustflame.2018.02.011](https://doi.org/10.1016/j.combustflame.2018.02.011). |
| [moulin_etal_2019](./moulin_etal_2019) | stability analysis of a 3-D incompressible flow around a rectangular prism using the mAL preconditioner | Moulin, J., Jolivet, P., & Marquet, O. (2019). Augmented Lagrangian preconditioner for large-scale hydrodynamic stability analysis. _Computer Methods in Applied Mechanics and Engineering_, 351, 718-743. doi:[10.1016/j.cma.2019.03.052](https://doi.org/10.1016/j.cma.2019.03.052). |
| [pralits_etal_2010](./pralits_etal_2010) | bifurcation analysis of a 2-D incompressible flow around a rotating cylinder | Pralits, J. O., Brandt, L., & Giannetti, F. (2010). Instability and sensitivity of the flow around a rotating circular cylinder. _Journal of Fluid Mechanics_, 650, 513–536. doi:[10.1017/S0022112009993764](https://doi.org/10.1017/S0022112009993764). |
| [schulke_etal_2026](./schulke_etal_2026) | bifurcation analysis and time-domain nonlinear simulation of a lean premixed inverted conical flame | Schulke, G., Wang, C., & Douglas, C. M. (2026). A harmonic-balance model of subcritical instability in lean premixed inverted conical flames. _Journal of Engineering for Gas Turbines and Power_. doi:[10.1002/jegt.70184](https://doi.org/10.1002/jegt.70184). |
| [sipp_lebedev_2007](./sipp_lebedev_2007) | weakly nonlinear analysis of 2-D incompressible flows around a circular cylinder and over an open square cavity | Sipp, D., & Lebedev, A. (2007). Global stability of base and mean flows: a general approach and its applications to cylinder and open cavity flows. _Journal of Fluid Mechanics_, 593, 333–358. doi:[10.1017/S0022112007008907](https://doi.org/10.1017/S0022112007008907). |
| [sipp_marquet_2013](./sipp_marquet_2013) | resolvent analysis of a 2-D incompressible boundary layer over a flat plate | Sipp, D., & Marquet, O. (2013). Characterization of noise amplifiers with global singular modes: the case of the leading-edge flat-plate boundary layer. _Theoretical and Computational Fluid Dynamics_, 27, 617-635. doi:[10.1007/s00162-012-0265-y](https://doi.org/10.1007/s00162-012-0265-y). |
| [wang_etal_2024](./wang_etal_2024) | global linear and nonlinear analysis of an axisymmetric lean premixed V-flame | Wang, C., Douglas, C. M., Guan, Y., Xu C., & Lesshafft, L. (2024). Onset of global instability in a premixed annular V-flame. _Journal of Fluid Mechanics_, 998, A23. doi:[10.1017/jfm.2024.869](https://doi.org/10.1017/jfm.2024.869). |