#%%
#########################################################################
## Method 1 (blackbox method): Call CC3D file in each iteration
# Doesn't work, plus no control over simulation
##########################################################################
from cc3d import *
from cc3d.CompuCellSetup.CC3DCaller import CC3DCaller

for i in range (3):
    for j in range (3):
        for k in range (3):
            adhenergy = [i,j,k]
            simx = CC3DCaller(cc3d_sim_fname = '/home/admincordoba/Documents/Adhesividad/adhesion_xmlpy/adhesion_xmlpy.cc3d', 
                              output_dir = '/home/admincordoba/Documents/Adhesividad/Output', 
                              sim_input = adhenergy).run()
            simname = 'phenotype' + ' ' + str(i) + ',' + str(j) + ',' + str(k)
simname = simx['result']
