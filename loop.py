import os
# Load required standard modules
import numpy as np
import math
import pyproj
import itertools
import matplotlib
from matplotlib import colormaps
from matplotlib import pyplot as plt
from combis import Combis
from combis import normd
from covariance_propagation import FullEstimation
from tudatpy.interface import spice

## Define a set of radar positions for grid search
nposit = 100 # number of positions
nradars = 1 # number of radars per iteration
range_cadence = 1 #0.1 #1.0 #10
eleangle = 5.

# Load spice kernels
spice.load_standard_kernels()
kernels = ['/home/neumwl/TudatProjects/de438.bsp', '/home/neumwl/TudatProjects/sat427.bsp',
           '/home/neumwl/TudatProjects/enceladus_ssd_230702_v1.tpc']
#                      '/home/neumwl/TudatProjects/pck00010.tpc']
spice.load_standard_kernels(kernels)

print(os.environ['CONDA_DEFAULT_ENV'])

## Print the number of all combinations of radars over given positions
print("\nNumber of all possible combinations of", nradars, "radars in", nposit, "positions:", len(Combis.Combislist(nposit,nradars)))

l=0
while l < len(Combis.Combislist(nposit,nradars)):
    print('\nl =',l)
    #print(Combis.Combislist(nposit,nradars))
    #print(Combis.Coordiarray(Combis.Combislist(nposit,nradars)))
    FullEstimation.estim(l,Combis.Coordiarray(Combis.Combislist(nposit,nradars)),nradars,range_cadence,eleangle)
    print(min(normd))
    l += 1

maxi=max(normd)
maxiarg=np.argmax(normd)

modnor=[]
modnor=normd.copy()
selection=10

print('\nMinima and their arguments')
for i in range(0,selection):
    globals()['mini' + str(i+1)] = min(modnor)
    globals()['miniarg' + str(i+1)] = np.argmin(modnor)
    globals()['miniarg' + str(i+1)] = globals()['miniarg' + str(i+1)].astype(int)
    modnor[globals()['miniarg' + str(i+1)]] = [1000.]
    print(globals()['mini' + str(i+1)], globals()['miniarg' + str(i+1)])

print('\nMaximum and its argument')
print(max(normd), np.argmax(normd))

#np.savetxt(str(nradars) + 'rad_' + str(nposit) + 'pos_cad' + str(range_cadence) + '_ele' + str(eleangle) + '_allpar_formal.out', [])

radcoor1=[]
for i in range(len(normd)):
    radcoor1=normd[i].copy()
    for element in Combis.Combislist(nposit,nradars)[i]:
        for elt in element:
            radcoor1.append(elt)
    with open(str(nradars) + 'rad_' + str(nposit) + 'pos_cad' + str(range_cadence) + '_ele' + str(eleangle) + '_allpar_formal.out', "ab") as f:
        np.savetxt(f, [radcoor1])

with open(str(nradars) + 'rad_' + str(nposit) + 'pos_cad' + str(range_cadence) + '_ele' + str(eleangle) + '_allpar_formal.out', "ab") as f:
    f.write(b"\n")
    for i in range(0, selection):
        radcoor2 = globals()['mini' + str(i + 1)].copy() #radcoor1=normd[i].copy()
        for element in Combis.Combislist(nposit, nradars)[globals()['miniarg' + str(i+1)]]:
            for elt in element:
                radcoor2.append(elt)
        np.savetxt(f, np.column_stack(radcoor2))
    maxx = max(normd).copy()
    maxxarg = np.argmax(normd).copy()
    for element in Combis.Combislist(nposit, nradars)[maxxarg]:
        for elt in element:
            maxx.append(elt)
    np.savetxt(f, np.column_stack(maxx))

#print('\nAll radar coordinate combinations (Combis.Combislist(nposit,nradars))')
#print(Combis.Combislist(nposit,nradars))
print('\nMinima radar coordinate combinations')
print(Combis.Combislist(nposit,nradars)[miniarg1])
print(Combis.Combislist(nposit,nradars)[miniarg2])
print(Combis.Combislist(nposit,nradars)[miniarg3])
print(Combis.Combislist(nposit,nradars)[miniarg4])
print(Combis.Combislist(nposit,nradars)[miniarg5])
print(Combis.Combislist(nposit,nradars)[miniarg6])
print(Combis.Combislist(nposit,nradars)[miniarg7])
print(Combis.Combislist(nposit,nradars)[miniarg8])
print(Combis.Combislist(nposit,nradars)[miniarg9])
print(Combis.Combislist(nposit,nradars)[miniarg10])

gtdata = np.loadtxt('K2_ground_track.out', delimiter=',')
xx = gtdata[:,0]
yy = gtdata[:,1]

radcoor=[]
for element in Combis.Coordiarray(Combis.Combislist(nposit,nradars)):#Combis.Combislist(nposit,nradars):
    for elt in element:
        #print('element', elt)
        radcoor.append(elt)
        #for e in elt:
        #    radcoor.append(e)

if nradars == 1:
    zz = radcoor[0:nposit]
    ww = radcoor[nposit:2*nposit]
    print(zz)
    print(ww)
    """for i in range(len(zz)):
        if zz[i] == -90. and ww[i] == 0.:
            indpop=i
    zz.pop(indpop)
    ww.pop(indpop)
    normd.pop(indpop)"""
else:
    radcoor3 = []
    cc = []
    print(Combis.Combislist(nposit, nradars)[globals()['miniarg' + str(1)]])
    for element in Combis.Combislist(nposit, nradars)[globals()['miniarg' + str(1)]]:
        for elt in element:
            radcoor3.append(elt)
    print(radcoor3)
    zzz = radcoor3[0::2]
    www = radcoor3[1::2]

# coordinates of the sample positions nposit
longi = Combis.fibonacci_sphere(nposit)[0::2]
latit = Combis.fibonacci_sphere(nposit)[1::2]

minimumofnorm=np.array(min(normd))

plt.figure(figsize=(9, 5), dpi=400)
plt.title("Ground track of Orbiter")
plt.xlabel('Longitude [deg]')
plt.ylabel('Latitude [deg]')
plt.xticks(np.arange(-150, 200, step=50))
plt.xlim([min(xx), max(xx)])
plt.yticks(np.arange(-80, 100, step=20))
plt.ylim([-90, 90])
plt.grid()
hex_list = ['#d62728', 'fde725', '#a0da39', '#4ac16d', '#1fa187', '#277f8e', '#365c8d', '#46327e', '#440154']
if nradars == 1:
    print('nradars=1')
    sc1 = plt.scatter(longi, latit, marker='.', s=10, c='blue', label="")
    sc = plt.scatter(zz, ww, marker='.', s=60, c=normd, cmap=Combis.get_continuous_cmap(hex_list, float_list=[0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9, 0.95, 1]))#Combis.get_continuous_cmap(hex_list, float_list=[0, 0.01, 0.02, 0.03, 0.05, 0.1, 0.25, 0.5, 1]))#Combis.get_continuous_cmap(hex_list, float_list=[0, 0.005, 0.01, 0.05, 0.1, 0.25, 0.5, 1]))#
    plt.colorbar(sc)
else:
    sc1 = plt.scatter(longi, latit, marker='.', s=60, c='blue', label="")
    sc = plt.scatter(zzz, www, marker='.', s=60, c='red', label="")#Combis.get_continuous_cmap(hex_list, float_list=[0, 0.005, 0.01, 0.05, 0.1, 0.25, 0.5, 1]))
textstr = '\n'.join((
    r'Number of radar transponders = $%d$' % (int(nradars), ),
    r'Number of sample positions = $%d$' % (int(nposit), ),
    r'Norm minimum [m] = $%.5f$' % (minimumofnorm[0], ),))
props = dict(boxstyle='square', facecolor='white', edgecolor='white', alpha=0.)
plt.text(-177.0, 87.0, textstr, fontsize=10, verticalalignment='top', horizontalalignment='left', bbox=props)
textstr = '\n'.join((
    r'Range cadence [s] = $%d$' % (range_cadence, ),
    r'Elevation angle [deg] = $%d$' % (eleangle, ),))
props = dict(boxstyle='square', facecolor='white', edgecolor='white', alpha=0.)
plt.text(70.0, 87.0, textstr, fontsize=10, verticalalignment='top', horizontalalignment='left', bbox=props)
plt.scatter(xx, yy, marker='.', s=0.05, c='black')
plt.tight_layout()
plt.savefig(str(nradars) + 'rad_' + str(nposit) + 'pos_cad' + str(range_cadence) + '_ele' + str(eleangle) + '_allpar_formal.png')
plt.show()

"""tuples=[]
tuples=[Combis.Combislist(nposit,nradars)[miniarg1], Combis.Combislist(nposit,nradars)[miniarg2], Combis.Combislist(nposit,nradars)[miniarg3], Combis.Combislist(nposit,nradars)[miniarg4], Combis.Combislist(nposit,nradars)[miniarg5], Combis.Combislist(nposit,nradars)[miniarg6], Combis.Combislist(nposit,nradars)[miniarg7], Combis.Combislist(nposit,nradars)[miniarg8], Combis.Combislist(nposit,nradars)[miniarg9], Combis.Combislist(nposit,nradars)[miniarg10]]

mincoor=[]
for element in tuples:
    for e in element:
        mincoor.append(e)

print('mincoor =',mincoor)

nradars=2*nradars
nposit=selection
print("\nNumber of all possible combinations of", nradars, "radars in", nposit, "positions:", len(Combis.Combislist2(nposit,nradars,mincoor)))
print(Combis.Combislist2(nposit,nradars,mincoor), len(Combis.Combislist2(nposit,nradars,mincoor)))

l=0
while l < len(Combis.Combislist2(nposit,nradars,mincoor)):
    print('\nl =',l)
    FullEstimation.estim(l,Combis.Coordiarray(Combis.Combislist2(nposit,nradars,mincoor)),nradars)
    print('\nNorm difference', normd)
    print(min(normd))
    l += 1
"""