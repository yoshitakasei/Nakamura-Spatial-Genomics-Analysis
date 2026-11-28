# NakamuraXenium-Analysis
An analytical tool to be used with the 10X Xenium platform to compare spatial gene expression values.
Code written by Katerina Rademacher and Yoshitaka J Sei

This tool was designed with the following considerations:
1. A 10X Xenium spatial gene expression assay was completed and generated a Xenium output directory.
2. Using the Xenium Explorer application from 10X Genomics, a user exported .CSV files of all the cell IDs and cell areas from the regions of interest.
3. A user wants to know which genes are differentially expressed between 2 groups within defined regions of interest.

Getting Started:
1. Make sure that your computer has the following installed: R (this was tested on version 4.4.2) and RStudio (this was tested on version 2023.06.0+421)
2. Download the whole repository as a .ZIP file, and extract the contents of the file into a working directory of your choice.
3. Copy the CSV files exported from the Xenium Explorer (v4) into the included "2_RegionSelection" directory.
4. Install any necessary libraries through CRAN before executing the library commands to load them. 
5. Execute each script in their numerical order (note, script3 is optional and not needed to complete the analysis). 
6. Use either the percell (each cell is an n) or avg (all cells are averaged together for each animal) to conduct differential gene expression analysis
7. Example files are included, with the expected outputs given in each directory. Test data can be downloaded here <https://doi.org/10.5281/zenodo.24636502>

