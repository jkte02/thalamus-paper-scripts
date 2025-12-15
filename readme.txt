Note: All scripts in this repository were developed to support the specific goals, data structures, and modelling decisions of our research context. We share them here to promote transparency and in the hope that they may be helpful as a guide or starting point for researchers implementing related Bayesian multilevel analyses in other settings.

Documents are organized into folders corresponding to each analysis: (1) FC-memory, (2) univariate-memory, and (3) FC-PISC.

Within each analysis folder:

1. A master dataset (`*_master_dataset.rds`) used as input for all models in that analysis
2. R scripts prefixed with "BML_" for fitting the Bayesian multilevel models (with example fitted model objects, `*_model.rds`, provided)
3. R scripts prefixed with "visuals-BML_" for visualizing and summarizing results from the fitted BML models

Script order:

Run the `BML_*.R` scripts to fit the models --> then run the corresponding `visuals-BML_*.R` scripts to visualize the results (or load the provided `*_model.rds` files).