#This will tell us which simulations still need to be run

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import math
import statistics
import Edgedatfunctions as ed
import MSDfunctions as msd
import BCPM_Classes as clas
import plotly.graph_objects as go

from matplotlib.colors import TABLEAU_COLORS, same_color
from matplotlib.pyplot import cm
from matplotlib import cm
import time

lege = []

tle = "Edge match ratio vs timestep"


##############################################################

#pval = ["p0_4", "p0_4p12", "p0_4p25", "p0_4p37","p0_4p5", "p0_4p62", "p0_4p75", "p0_5p0", "p0_5p5", "p0_6"]

#pval2 =['$p_{0}=4$', '$p_{0}=4.12$', '$p_{0}=4.25$','$p_{0}=4.37$','$p_{0}=4.5$', '$p_{0}=4.62', '$p_{0}=4.75$', '$p_{0}=5$', '$p_{0}=5.5$', '$p_{0}=6.0$']


#pvald = [4.0, 4.12, 4.25, 4.37, 4.5, 4.62, 4.75, 5.0, 5.5, 6.0] 

###Mainline

#pval = ["p0_4", "p0_4p25", "p0_4p5", "p0_4p75", "p0_5", "p0_5p25", "p0_5p5", "p0_6"]

#pval2 = ['$p_{0}=4$', '$p_{0}=4.25$','$p_{0}=4.5$', '$p_{0}=4.75$', '$p_{0}=5$', '$p_{0}=5.25', '$p_{0}=5.5', '$p_{0}=6$']

#pvald = [4.0, 4.25, 4.5, 4.75, 5, 5.25, 5.5, 6]

#####

#Without p0_4

pval =  ["p0_4p25", "p0_4p5", "p0_4p75", "p0_5", "p0_5p25", "p0_5p5", "p0_6"]

pval2 = ['$p_{0}=4.25$','$p_{0}=4.5$', '$p_{0}=4.75$', '$p_{0}=5$', '$p_{0}=5.25', '$p_{0}=5.5', '$p_{0}=6$']

pvald = [4.25, 4.5, 4.75, 5, 5.25, 5.5, 6]



nshape = len(pvald)

#Bi = ["0.5", "1.5", "2.5", "3.5",  "4.5",  "5.5", "6.5", "7.5", "8.5", "9.5", "10.5",  "11.5", "12.5", "13.5", "14.5",  "15.5", "16.5", "17.5",  "18.5"]

#Bi = ["0.5", "1.5", "2.5", "3.5",  "4.5",  "5.5", "6.5", "7.5", "8.5", "9.5"]

Bi = ["0.0", "1.0", "2.0", "3.0",  "4.0",  "5.0", "6.0", "7.0", "8.0", "9.0", "10.0",  "11.0", "12.0", "13.0", "14.0",  "15.0", "16.0", "17.0",  "18.0"]


nbicouple = len(Bi)

#Birange = [0.25, 0.75, 1.25, 1.25, 1.75, 2.25, 2.75, 3.25, 3.75, 4.25, 4.75, 5.25, 5.75,  6.25,  6.75,  7.25, 7.75,  8.25,  8.75,  9.25]

#Birange = [0.25, 0.75, 1.25, 1.75, 2.25, 2.75, 3.25, 3.75, 4.25, 4.75]



Birange = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0]

#Birangemagnif = [5.5, 5.75, 6.0, 6.25, 6.5, 6.75, 7.0, 7.25, 7.5, 7.75, 8.0, 8.25, 8.5, 8.75, 9.0, 9.25, 9.5, 9.75]

vlen = len(pval)
blen = len(Birange)

Binum = [0]*(vlen*blen)
colorssc = [0]*(vlen*blen)
colorsm = [0]*(vlen*blen)

colorwhl = ["red", "blue", "green" ,"purple", "orange", "pink", "brown", "gray", "olive", "cyan", "gold", "navy", "lightsalmon", "chocolate", "navajowhite", "cornsilk", "beige", "lime", "aquamarine", "slateblue", "fuchsia"]

for i in range(0,blen):
    for j in range(0,vlen):
        colorssc[i+blen*j] = 10*(vlen+1)
        colorsm[i+blen*j] = colorwhl[vlen]
        Binum[i+blen*j] = Birange[i]

#Let's also work on a scatter plot
edgemax = []

nlines = 0

snum5 = ["seed12T5", "seed14T5", "seed15T5", "seed16T5"]

nseedsT5 = len(snum5)

#snum10


snum15 = ["seed12T15", "seed14T15", "seed15T15", "seed16T15"]

nseedsT15 = len(snum15)

xvals = np.array(pvald)
yvals = np.array(Birange)
#yvalsmagnif = np.array(Birangemagnif)
[X,Y] = np.meshgrid(xvals, yvals)
levels = np.linspace(len(xvals),len(yvals))
zcont = np.zeros((len(yvals),len(xvals)))
zcontstd = np.zeros((len(yvals),len(xvals)))
#[X2,Y2] = np.meshgrid(xvals,yvalsmagnif)
#levels2 = np.linspace(len(xvals),len(yvalsmagnif))
#zcontmagnif = np.zeros((len(yvalsmagnif), len(xvals)) )
[X3,Y3] = np.meshgrid(xvals,yvals)
levels3 = np.linspace(len(xvals),len(yvals))
rdistcont = np.zeros((len(yvals),len(xvals)))
rdispcont = np.zeros((len(yvals),len(xvals)))
distoverdisp = np.zeros((len(yvals),len(xvals)))
velcont = np.zeros((len(yvals),len(xvals)))


#First let's get the number of lines in each file

sampfile = pval[0]+ snum5[0] + "Bi_" + Bi[0] + "edgematch.dat"
#sampfile2 = pval[0]+snum[0]+"Bi_" + Bi[0] + "neighchangesfix.dat"
sampfile3 = pval[0] + snum5[0] + "Bi_" + Bi[0] + "region.dat"
nlines = ed.getlines(sampfile)
#nlines2 = ed.getlinesneigh(sampfile2)
npoints, nxx, latti, ncells = msd.getinforegion(sampfile3)

rad3 = math.sqrt(3)
Lat = 1
if latti == 2:
    Lat = math.sqrt(2/rad3)

ny = npoints/nxx
Xmin = Lat
Xmax = (nxx+0.5)*Lat
Ymin = rad3*Lat/2
Ymax = rad3*Lat*ny/2

skip2 = 10

cmapf = plt.get_cmap('rainbow',nbicouple)
cmaptemp = plt.get_cmap('tab20',nseedsT5)
endlist = nlines-math.floor(nlines/10)

endrise = nlines-math.floor(nlines/100)

#############################################################
#Now we get the data

pval = ["p0_4p25", "p0_4p5", "p0_4p75", "p0_5", "p0_5p25", "p0_5p5", "p0_6"]


ed.checkfileexist(nlines,nshape,nbicouple,nseedsT5,pval,Bi,snum5,"edgematch.dat")


ed.checkfileexist(nlines,nshape,nbicouple,nseedsT15,pval,Bi,snum15,"edgematch.dat")


