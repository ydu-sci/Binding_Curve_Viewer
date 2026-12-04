=======
Scripts
=======

All the below scripts can be found in `GitHub Page <https://github.com/ydu-sci/Binding_Curve_Viewer/tree/main/src/scripts>`_.

association_curve_fitting.py
============================
This script was used to generate the Figure 3 in the :ref:`paper<bcv_paper>`.

ic50.py
=======
This script was used to generate the Figure 4 in the :ref:`paper<bcv_paper>`.

ki_app_calc.py & ki_app_calc_small_insert.py
============================================
This script was used to generate the Figure 5 in the :ref:`paper<bcv_paper>`.

association_curve_fitting_SI_1.py
=================================
This script was used to generate the Figure S1, S2, and S3 in the supporting information.

association_curve_fitting_SI_2.py
=================================
This script was used to generate the Figure S4 and S5 in the supporting information.

ki_app_calc_mpmath.py
=====================
This script was used to generate the Figure S10 in the supporting information.

pl_kd_relationship_perc.py
==========================
This script was used to generate the Figure S11 in the supporting information.

detailed_kd_ki_pl.py
====================
This script was used to generate the Figure S12 in the supporting information.

cubic_equation_rounding_error.py
================================
This script demonstrated that the rounding errors in cubic equation could be avoided by using the correct unit.

bcv2_softwarex_analyses.R
=========================
This script reproduces the analyses of Section 3 and of the Supplementary Material of the article describing version 2.0. It sources the functions of the four R Shiny applications unchanged, so with the default settings it gives the same results as the applications. Usage, from the repository folder: ``Rscript src/scripts/bcv2_softwarex_analyses.R . out [parts]``, where parts is a comma-separated subset of base, grid, start, noise, boot, valid, time and figs (default: all; about 30 min on one CPU core).

numerical_accuracy_values.R & numerical_accuracy_reference.py
=============================================================
These scripts test the numerical accuracy of the double-precision routines of the R Shiny applications (Supplementary Text S1 of the version 2.0 article). The R script evaluates the routines for 3000 parameter sets per routine within the input limits of the applications; the Python script recomputes every value with 60-digit arithmetic (mpmath) and reports the relative errors. Usage: ``Rscript src/scripts/numerical_accuracy_values.R . accuracy_out``, then ``python src/scripts/numerical_accuracy_reference.py accuracy_out``.
