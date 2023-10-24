Analysis of two-factor EPIC methylation array and O-Link NPX protein expression data.

The entry point to the proteomics analysis is proteomics/NPX_load_data_and_wrangle.R,
with NPX_clustering.R being the second step.

The entry point to the EPIC analysis is EPIC_analysis.R (since there was less here, this is all done in a single script).

The main question was a two-factor question: expression ~ disease * obesity

But obesity had very little effect, so most of the results are focused on disease.

Since there weren't any non-diseased EPIC individuals, that analysis is rather short. 

as usual, contact Jeremy (chaco001@umn.edu) with any questions!