# Southeast Alaska Outside Demersal Shelf Rockfish Assessment

The Southeast Outside subdistrict (SEO) of the Gulf of Alaska (GOA) demersal shelf rockfish (DSR) complex (yelloweye, quillback, copper, rosethorn, China, canary, and tiger rockfish) is assessed on a biennial cycle, 
with a full stock assessment conducted every second year. The SEO area is comprised of four management sections: East Yakutat (EYKT), Northern Southeast Outside (NSEO), Central Southeast Outside (CSEO), and
Southern Southeast Outside (SSEO). Yelloweye rockfish (*Sebastes ruberrimus*) have been managed as a Tier 5 stock, where $F_{OFL}$ = *M* and $maxF_{ABC}$ = *0.75* * *M*. The other species in the complex are managed as 
Tier 6. Prior to 2022, the stock assessment was based on biomass estimates of yelloweye rockfish derived from Alaska Department of Fish and Game (ADF&G) submersible and ROV surveys. Harvest recommendations were established by applying an assumed mortality rate to the lower 90% confidence interval of the estimate as a hedge against uncertainty. The recommended acceptable biological catch (ABC) and overfishing level (OFL) for the current assessment are based on a random effects models (REMA) applied to the ROV biomass estimates and CPUE estimates of yelloweye rockfish in the International Pacific Halibut Commission
(IPHC) longline survey.

The assessments associated with this code can be found here:

* [2022 SAFE report](https://www.fisheries.noaa.gov/resource/data/2022-assessment-demersal-shelf-rockfish-stock-complex-southeast-outside-subdistrict)
* [2024 SAFE report](https://www.npfmc.org/wp-content/PDFdocuments/SAFE/2024/GOAdsr.pdf)
* [2026 SAFE report](https://www.npfmc.org/wp-content/PDFdocuments/SAFE/2026/GOAdsr.pdf)

### Repo directory: 

This repository will hold data, files and r script for the SEO DSR assessment that ADF&G performs as part of the NPFMC stock assessments.  This repository contains the following sub directories that contain different analysis that are part of the assessment.  They are:

1. **r:** This folder contains scripts for running the REMA assessment (REMA_run.R), preprocessing the IPHC index data (IPHC CPUE index.R), standardizing the IPHC index (IPHC CPUE sdmTMB analysis.R), and generating figures for the SAFE (biological_2026.R & catch figure.R)
2. **data:**  Files needed for running the assessment.
3. **outputs:** This folder will contain output files from various analysis.
4. **figures:** This folder will contain figures associated with the assessment.

*Notes:*

*1. This repo has been simplified from the previous repository to improve reproducibility. The scripts here were updated in 2026.*

*2. When the ADF&G biomass survey resumes, please see the past SEAK DSR repo for processing instructions (https://github.com/commfish/seak_seo_dsr/tree/main). This repo also contains Phils surplus production models.*

*3. The 2026 folder contains scripts for the bridging analysis used in the 2026 SAFE document.*

### How to run the assessment:

1. **Calculate yelloweye cpue in the IPHC longline survey (FISS)**: This will be a moving target as the IPHC website is undergoing continues revisions. In addition, these methods are currently underoing some revisions with the help of IPHC staff to better align with best practices.  Specifically, cpue estimates need to be adjusted for hook saturation.  To update the data, go to

    1. [FISS data query](https://www.iphc.int/data/fiss-data-query): This page will allow you to download the NPUE data for non-halibut and save it to the [`Data_processing/Data/IPHC_raw/`] folder. Follow the filters to select IPHC regulatory areas 3A and 2C and yelloweye rockfish in the "Select Non-Pacific halibut species" tab. Just above the "tableau" bar, there is the download button.  Press it, select "Crosstab" and then "CSV" and *Non-Pacific halibut data* and then download *Set and Pacific halibut data*.  Make sure you label this file with the year when saved to the proper folder.  In 2023 I had problem downloading and importing the csv files and had to download the excel file and then save as a csv file.  
    
    2. Get the hook adjustment factor data to correct CPUE estimators for hook saturation. This data is not posted regularly and may require a [data request](https://www.iphc.int/form/data-request).  If someone has already requested the most recent data it may be posted at [IPHC hook adjustments](https://www.iphc.int/data/fiss-survey-raw-survey-data/), Document IPHC-YEAR-FISS-HADJ.  The online data is a large, heavily formated excel sheet that will need some work to convert to csv file.      

    3. [FISS Halibut data](https://www.iphc.int/datatest/fiss-pacific-halibut-data): As of 2023 all the data you need is described above, but halibut data is also available here so I'm including it in case things change again.  In this arrangement of the data base you have to download the set data and halibut data separately and then merge them in the code.  

    4. [`YEAR/r/IPHC Survey CPUE index.R`]: Code for calculating IPHC CPUE index of abundance for use in the REMA model and the SS-SPM.  Use all stations that have encountered a yelloweye at least once in the time series. 

2. **Standardize the IPHC index**: Use sdmTMB to standardize the index. This is the 2026 SSC accepted approach.

3. **Run the REMA model**: Run the REMA model to get the biomass estimates. This script will provide all the necessary plots for the assessment.