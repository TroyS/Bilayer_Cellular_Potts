#This will be used to plot the bilayer edge match ratio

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
import sys
import json

#First we'll get the parameters

infile = "30cellEdgematchanalyinput.json"

with open(infile, "r") as infile:

    Paramdat = json.load(infile)
    
pval = Paramdat["Pval"]
pvald = Paramdat["Pvald"]
Bi = Paramdat["bi"]
seeds = Paramdat["Seeds"]
header = Paramdat["type"]

sampbody = header + "p0_" + pval[0] + seeds[0] + "Bi_" + Bi[0] 
sampedgefile = sampbody + "edgematch.dat"
sampregfile = sampbody + "region.dat"

np0 = len(pvald)
nbi = len(Bi)
nseeds = len(seeds)

nlinesed = ed.getlines(sampedgefile)
npoints, nxx, latti, ncells, ny, Xmin, Xmax, Ymin, Ymax = msd.getinforegion(sampregfile) 

endlist = nlinesed-math.floor(nlinesed/10)
endrise = nlinesed-math.floor(nlinesed/100)

getdatatimestar = time.perf_counter()

edgeinfo = clas.Edgematchdat()

for i in range(0,np0):
    pval[i] = "30cellA1080p0_" + pval[i]

edgeinfo.tsdat, edgeinfo.edgedat, edgeinfo.edgediff, edgeinfo.name = ed.getalldata(nlinesed,np0,nbi,nseeds,pval,Bi,seeds,"edgematch.dat")

edgeinfo.edgedatavg, edgeinfo.edgedatstd = ed.Avgoverendtime(edgeinfo.edgedat,np0,nbi,nseeds,endlist,nlinesed)

edgeinfo.edgerise, edgeinfo.edgeriseavg, edgeinfo.edgeristd = ed.getallrisetime(edgeinfo.edgedat,endlist,nlinesed,np0,nbi,nseeds)

enavgdat = clas.Edgedatavg()

enavgdat.tsdat, enavgdat.edge, enavgdat.edgestd  = ed.edgeavgoverseed(edgeinfo,nlinesed,np0,nbi)

#####
#Now we plot

figloop = 0

Birange = np.zeros(nbi)

for i in range(0,nbi):
    Birange[i] = float(Bi[i])/2

#Birange = birange.astype(str)

custom_yticks=Birange



bounds = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0]

xvals = np.array(pvald, dtype=float)
yvals = np.array(Birange)

print(edgeinfo.edgedatavg)

figloop = ed.plotregimemap(edgeinfo.edgedatavg,xvals,yvals,bounds,custom_yticks,1,figloop)

###################
plt.show()
