# Transparent Inference of Heterogeneity Through Resampling

This method estimates the exposure effect in hypothetical populations with different effect modifier prevalences using the transportability formula (Westreich et al., 2017) and resampling. Three key results are provided:
* 1) Efficient identification of heterogeneous and vulnerable populations
* 2) Estimation of the change in the exposure effect attributable to an increase in the prevalence of an effect modifier
* 3) Ranking of effect measures across multiple effect modifiers considering intersectional vulnerabilities
 
## Usage

This method can be run via Shiny app or as a function call in R. Please choose the option that is best suited for your needs.

* Shiny app: ideal for demonstration purposes, includes a toy dataset
    * Download the latest repository and run the bash script (R must be installed):
    ```
    git clone https://github.com/benmarhnia-lab/heterogeneity_resampling_approach.git
    cd Conditional-Bootstrap
    sh run.sh
    ```
* function call, `thrive()`: ideal for analysis on full dataset, includes parallelization options for faster computation (located in `THRIVE.R`)
    * See `test/case-study.Rmd` for an example

## Notes
* For developers, to help decipher the Shiny code, please see `docs.md` for a detailed description of variables. 
* For a more user-friendly walkthrough of the Shiny app, please see `test/walkthrough.pdf`. 