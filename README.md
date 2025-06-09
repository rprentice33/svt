# svt
Please first read either “Instructions to use example data” or “Instructions to prepare your own data”. Then read “Instructions to run script”. You will need Matlab to run these scripts. With any questions please contact rprentic@stanford.edu 

Instructions to run script

Step 1: We need to get bilinear interpolation parameters to run the inversion. To do this run the “get_interp_param.m”. To do this you will need to change the first 2 lines of code. Radius needs to equal the co-location radius and sub basin should be the name of the folder will the data in the “Data” folder

Step 2: Run inversion to get transform parameters above the water table. Open the “generate_FCD2.m”. Change the sub basin and radius variables at top to the same ones as step 1. The remaining parameters (s_fine, s_coarse, theta1, theta2, and are adjustable parameters that you can play around with. Run this script

Step 3: Run inversion to get transform parameters below the water table. Open “generate_FCD_below.m”. The instructions for variables that need to be adjusted are the same as step 2.

Step 4: Generate sediment type models and other plots to be view results. Open “create_sediment_type_model.m”. Change radius and sub basin based on previous steps. Change external_path to be a folder where you want the results to be stored. 

Instructions to use example data
Step 1 of “Instructions to prepare your own data” provides information about the contents and necessary documents to run the script. Please read this. In the Data folder, there are folders labeled after the sub basins located in the Central Valley of California. In each of these folders that has all of the files from step 1 of “Instructions to prepare your own data” will have everything you need to run the code. 

Instructions to prepare your own data
Step 1: Get data into proper file format
To run script with your own data these are the files and format needed:
Place all of these files into a folder in the Data folder (ex. If you create a folder called “folder” the path for each of these files will be “Data/folder/res_above…._)
XX is the co-location radius used for resistivity and sediment type profiles (well data)
res_above_avg_XX.csv 
Column 1: X Location
Column 2: Y Location
Column 3: Average resistivity above the water table

well_above_avg_XX.csv 
Note: X and Y locations should be same as res_above_avg_XX
Column 1: X Location
Column 2: Y Location
Column 3: Average % coarse above water table

res_below_avg_XX.csv 
Column 1: X Location
Column 2: Y Location
Column 3: Average resistivity above the water table

well_below_avg_XX.csv 
Note: X and Y locations should be same as res_below_avg_XX
Column 1: X Location
Column 2: Y Location
Column 3: Average resistivity below the water table