# A New (Old) Goodness of Fit Metric for Multidimensional Outcomes

A short paper by Tommy Jones and Mark J. Meyer describing a variation on
R-squared for multivariate outcomes. Read the [PDF](r-squared-short.pdf).

To compile the PDF from the LaTeX source, run `pdflatex r-squared-short.tex`
three times. It needs only the files in `figures/`.

To reproduce the results and rebuild the paper from R:

0. Make sure you have the data files stored in data-raw/
    They are available for download [here](https://drive.google.com/drive/folders/1bzXNWMJKJrIWn2nBtWxdM7mx1NPiWLVC?usp=sharing)
1. Run all scripts in R/ in numerical order, from "01-" to "05-"
2. Install the `bookdown` package, then knit r-squared-short.Rmd using RStudio or knitr
