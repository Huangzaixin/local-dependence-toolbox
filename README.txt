This toolbox helps readers to reproduce results in the paper "Generalized local Kendall's τ: a novel framework for uncovering nonlinear local dependence", published in Biometrics (Zaixin Huang & Zhengjun Zhang, 2026, Volume 82, Issue 3; https://doi.org/10.1093/biomtc/ujag132).

1. Operation Steps: Illustrated with Example 1
   Step 1: run configuration.m to add the necessary paths to MATLAB.
   Step 2: run data_examples/example_1/marginal distribution.R to characterize the distributional features of two variables.
   Step 3: run copula_estimation/main_example_1.m to estimate the copula model.
   Step 4: run data_examples/example_1/main.m to estimate global and local Kendall's tau between CSF FAM171A2 and total α-syn.
   Step 5: run ld_surfaces/type_I_surface.m and ld_surfaces/type_II_surface.m to draw two types of local dependence surfaces, respectively.
   Step 6: run quantile_dependence/main_diagonal.m and quantile_dependence/minor_diagonal.m to plot quantile Kendall's tau curves along the main and minor diagonals.

2. File Description
   For a complete directory structure and detailed file descriptions, please refer to filelist.xlsx.
   
3. Contact Information
   Author: Zaixin Huang
   Email: eric.huangzaixin@gmail.com
   Repository: https://github.com/huangzaixin/local-dependence-toolbox
   Note: Latest version can be downloaded from the GitHub repository. If you encounter any bugs or have suggestions, please contact us. We will update them on GitHub and acknowledge your contribution.

4. Languages
   MATLAB + R (tested under Matlab R2020a and R 4.4.1).

5. Update History
   Current version: 2026-03-15
   History versions: 2018-01-04, 2023-01-01, 2025-03-16

6. License
   This toolbox is free for academic and non-commercial research use by students, faculty, and researchers. For commercial use, please contact the author for licensing terms.


