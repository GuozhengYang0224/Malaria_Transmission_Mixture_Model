# A novel latent class model for classifying malaria transmission from gametocytemic hosts to mosquitoes


## Overview
This repository contains R code for fitting Poisson-based and negative binomial-based mixture models to classify malaria transmitter types using mosquito feeding assay data. All analyses were conducted using R v4.4.2. 


## Scripts
<CodeBlock language="markdown">The four scripts `PMM_constant.R`, `PMM_covariate.R`, `NBMM_constant.R`, and `NBMM_covariate.R` contain functions for fitting Poisson mixture models (PMMs) and negative binomial mixture models (NBMMs) with constant or covariate-dependent class-membership probabilities, as indicated by their filenames.</CodeBlock>

Within each script, model parameters are annotated, and functions for both two-class and three-class models are provided. These include functions for calculating the observed log-likelihood and posterior class probabilities, running the expectation-maximization (EM) algorithm, and providing a unified interface for fitting either two-class or three-class models.


## Folder: Data
This folder contains 7 mosquito feeding assay datasets used for model fitting. The datasets have been cleaned, with complete cases prioritized for model fitting. All datasets were obtained from previously published studies as listed below: 

### Tanzania

Lin, J. T., Mathias, D. K., Yang, G., Loya, M., Muller, M. S., Basham, C., Nyasembe, V., Amagai, K., Rutha, I., Gaither, C., Nyange, M., Said, H., Chhetri, S. B., Swinehart, B., Lin, F. C., Dinglasan, R. R., Juliano, J. J., Tarimo, B., & Ngasala, B. (2026). Uneven Plasmodium falciparum Transmission and Cryptic ovale Transmission From the Asymptomatic Reservoir in Bagamoyo, Tanzania. *The Journal of infectious diseases*, 233(5), 924–933. https://doi.org/10.1093/infdis/jiaf634

### Gambia / Cameroon / Burkina Faso 

Stone, W. J. R., Campo, J. J., Ouédraogo, A. L., Meerstein-Kessel, L., Morlais, I., Da, D., Cohuet, A., Nsango, S., Sutherland, C. J., van de Vegte-Bolmer, M., Siebelink-Stoter, R., van Gemert, G. J., Graumans, W., Lanke, K., Shandling, A. D., Pablo, J. V., Teng, A. A., Jones, S., de Jong, R. M., Fabra-García, A., … Jore, M. M. (2018). Unravelling the immune signature of Plasmodium falciparum transmission-reducing immunity. *Nature communications*, 9(1), 558. https://doi.org/10.1038/s41467-017-02646-2

### Burkina Faso

Ouédraogo, A. L., Bousema, T., Schneider, P., de Vlas, S. J., Ilboudo-Sanogo, E., Cuzin-Ouattara, N., Nébié, I., Roeffen, W., Verhave, J. P., Luty, A. J., & Sauerwein, R. (2009). Substantial contribution of submicroscopical Plasmodium falciparum gametocyte carriage to the infectious reservoir in an area of seasonal transmission. *PloS one*, 4(12), e8410. https://doi.org/10.1371/journal.pone.0008410

Churcher, T. S., Bousema, T., Walker, M., Drakeley, C., Schneider, P., Ouédraogo, A. L., & Basáñez, M. G. (2013). Predicting mosquito infection from Plasmodium falciparum gametocyte density and estimating the reservoir of infection. *eLife*, 2, e00626. https://doi.org/10.7554/eLife.00626

### Burkina Faso

Barry, A., Bradley, J., Stone, W., Guelbeogo, M. W., Lanke, K., Ouedraogo, A., Soulama, I., Nébié, I., Serme, S. S., Grignard, L., Patterson, C., Wu, L., Briggs, J. J., Janson, O., Awandu, S. S., Ouedraogo, M., Tarama, C. W., Kargougou, D., Zongo, S., Sirima, S. B., … Bousema, T. (2021). Higher gametocyte production and mosquito infectivity in chronic compared to incident Plasmodium falciparum infections. *Nature communications*, 12(1), 2443. https://doi.org/10.1038/s41467-021-22573-7

### Uganda

Andolina, C., Rek, J. C., Briggs, J., Okoth, J., Musiime, A., Ramjith, J., Teyssier, N., Conrad, M., Nankabirwa, J. I., Lanke, K., Rodriguez-Barraquer, I., Meerstein-Kessel, L., Arinaitwe, E., Olwoch, P., Rosenthal, P. J., Kamya, M. R., Dorsey, G., Greenhouse, B., Drakeley, C., Staedke, S. G., … Bousema, T. (2021). Sources of persistent malaria transmission in a setting with effective malaria control in eastern Uganda: a longitudinal, observational cohort study. *The Lancet. Infectious diseases*, 21(11), 1568–1578. https://doi.org/10.1016/S1473-3099(21)00072-4

Rek, J., Blanken, S. L., Okoth, J., Ayo, D., Onyige, I., Musasizi, E., Ramjith, J., Andolina, C., Lanke, K., Arinaitwe, E., Olwoch, P., Collins, K. A., Kamya, M. R., Dorsey, G., Drakeley, C., Staedke, S. G., Bousema, T., & Conrad, M. D. (2022). Asymptomatic School-Aged Children Are Important Drivers of Malaria Transmission in a High Endemicity Setting in Uganda. *The Journal of infectious diseases*, 226(4), 708–713. https://doi.org/10.1093/infdis/jiac169


## Folder: Simulation

<CodeBlock language="markdown">The 4 scripts `Simulation_PMM.R`, `Simulation_PMMC.R`, `Simulation_NBMM.R`, and `Simulation_NBMMC.R` perform simulation studies for mixture models with constant or covariate-dependent membership probabilities. The parameters used to generate simulated datasets are specified in each script and can be adjusted to explore different simulation scenarios. Simulation outputs are saved in the corresponding folders, as indicated by their names. The `Simulation_Results.R` script consolidates and organizes these outputs for reporting.</CodeBlock>


## Folder: CV

<CodeBlock language="markdown">This folder contains R scripts for performing 10-fold cross-validation (CV). Model-specific CV functions are implemented in separate scripts, as indicated by their filenames. The `CV.R` script provides a generalized function for running CV across models, with outputs including the number of observations successfully evaluated and the number of observations assigned to each transmitter class.</CodeBlock> 

For zero-inflated Poisson regression (ZIP), zero-inflated negative binomial regression (ZINB), and mixture models, the outputs include both cross-validation mean squared error (CVMSE) and classification results. For regular Poisson and negative binomial regression models, only CVMSE is reported, as these models do not classify observations into latent transmitter classes. 


## Folder: Model Evaluation

<CodeBlock language="markdown">The `Model_evaluation.R` script contains functions for calculating model evaluation metrics, as described in the code annotations. These functions are used to evaluate model performance across datasets.</CodeBlock> 

The remaining scripts are named according to the datasets used for model fitting. For each dataset, models are first fitted, and a summary output is generated, including AIC, BIC, MSE, normalized Shannon entropy, and the number of observations assigned to each identified transmitter class. Subsequently, 10-fold CV is performed, with outputs including CVMSE, the number of observations successfully evaluated, and the number of observations assigned to each transmitter class based on the test-fold observations. 


## Folder: Visualization

<CodeBlock language="markdown">This folder contains dataset-specific scripts for generating summary statistics and figures for the benchmark models and selected best-fitting mixture models. The generated figures are saved in the `Figures` folder for organization for publication. </CodeBlock> 


## Folder: Figures

<CodeBlock language="markdown">The two csv files `PMM_class.csv` and `OR_Forest.csv` are manually prepared for figure generation. The `PMM_class.csv` file is used to visualize the distribution of identified transmitter types across datasets. The `OR_Forest.csv` file is used to generate a forest plot showing factors associated with classification of transmitter types.
The rds files contain figure objects generated during model fitting for each dataset. The `Figure_Output.R` script uses these files to combine figures and generate high-resolution figures for publication.</CodeBlock> 
