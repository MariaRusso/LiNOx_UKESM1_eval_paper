############################################################################
import matplotlib
#from matplotlib import cm
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
#import matplotlib.mlab as mlab
from matplotlib.ticker import NullLocator, ScalarFormatter
import cartopy
import cartopy.crs as ccrs
from cartopy.mpl.ticker import (LongitudeFormatter, LatitudeFormatter,LatitudeLocator, LongitudeLocator)
from scipy.stats import wasserstein_distance
import os
import cf
import pickle
import numpy as np
import numpy.ma as ma
import time
import glob
#################################

#################################
# INPUT
#################################
# Inputdir
inputdir='/gws/ssde/j25a/ukca/vol2/mrrusso/LiNOx_paper/Data/VISION_ATom/'
# Outdir
outdir='/gws/ssde/j25a/ukca/vol2/mrrusso/LiNOx_paper/Plots/'
# Select which gridded data to read/plot (see DATASET INPUT below)
select_source=[1,3,4,5,6]
# Select species: choose 'Ozone', 'NOx', 'Ozone_NOx_colocated', 'NOx_O3_colocated', 'Ozone_CO_masked', 'NOx_CO_masked'
selected_species='NOx'
# Select y axis for vertical profile plots (in km):
yplot = [0,13.9]
xplot1 = 205 # 510  for NOx?
# Select which plots to make
l_plot_map=False ; l_mapdiff=False 
l_plot_hist=True
l_plot_VP=False
# Select vertically stacked histogram at 500m res (True) or single histogram for 9-13km (False)
# if False, vertical plot is disabled
l_v_stacked_hist=False
# Select if journal-formatted pictures (shorter title and labelled with letters)
l_add_legend=False
l_extra_label=True ; extra_label='c)'
# Select how to subset data before processing
l_subset_time=True ; start_t='2016-01-01' ; end_t='2018-12-31'
l_subset_lats=True ; selected_lats=[30,60]   
l_subset_longs=False ; selected_longs=[-60,-10]
l_subset_alts=True ; selected_alts=[5,11] 

#################################
# ADDITIONAL INPUT
#################################
# Select plotting region (for map)
#plot_region=[-179.9,179.9,-90,90] ; coastline_res='110m'
plot_region=[0,360,-90,90] ; coastline_res='110m'
if select_source[0] == 0 and selected_species == "NOx":
    plot_region=[210,30,0,90]

# Options for interquartile range visualisation 
l_errorbars=True ; l_all_shading=False
l_marker=False
# Values for colourscale in maps
lin_lev=[1,2,3,4,5,6,7,8,9]
log_lev_nox=[3,7,10,30,70,100,300,700,1000]
diff_lev=[-25,-20,-15,-10,-5,5,10,15,20,25]
# Sequential colour scales (10 colours - from https://colorbrewer2.org/)
# white to blue; white to purple; white to red; yellow to red/brown; pink to magenta; yellow to green
w2b=['#ffffff','#f7fbff','#deebf7','#c6dbef','#9ecae1','#6baed6','#4292c6','#2171b5','#08519c','#08306b']
w2p=['#ffffff','#f7fcfd','#e0ecf4','#bfd3e6','#9ebcda','#8c96c6','#8c6bb1','#88419d','#810f7c','#4d004b']
w2r=['#ffffff','#fff5f0','#fee0d2','#fcbba1','#fc9272','#fb6a4a','#ef3b2c','#cb181d','#a50f15','#67000d']
y2r=['#ffffff','#ffffcc','#ffeda0','#fed976','#feb24c','#fd8d3c','#fc4e2a','#e31a1c','#bd0026','#800026']
y2b=['#ffffff','#ffffe5','#fff7bc','#fee391','#fec44f','#fe9929','#ec7014','#cc4c02','#993404','#662506']
p2m=['#ffffff','#fff7f3','#fde0dd','#fcc5c0','#fa9fb5','#f768a1','#dd3497','#ae017e','#7a0177','#49006a']
y2g=['#ffffff','#ffffe5','#f7fcb9','#d9f0a3','#addd8e','#78c679','#41ab5d','#238443','#006837','#004529']
# Diverging: blue to red; green to magenta
b2r=['#313695','#4575b4','#74add1','#abd9e9','#e0f3f8','#ffffff','#fee090','#fdae61','#f46d43','#d73027','#a50026']
g2m=['#276419','#4d9221','#7fbc41','#b8e186','#e6f5d0','#ffffff','#fde0ef','#f1b6da','#de77ae','#c51b7d','#8e0152']
# Colour choices, colour-blind-friendly for line plotting (from https://colorbrewer2.org/)
# all colour sequences are light to dark
greys=['#bababa','#878787','#4d4d4d','#1a1a1a']
blues= ['#9ecae1','#6baed6','#2171b5','#084594']
reds= ['#fcae91','#fb6a4a','#de2d26','#a50f15']
# color blind friendly: 4 diverging colours for line plots (brown to teal)
b2t=['#a6611a','#dfc27d','#80cdc1','#018571']
# color blind friendly: 3 different colours for line plots
col1= ['#1b9e77','#d95f02','#7570b3'] #  green - orange - purple
col2= ['#a6cee3','#1f78b4','#b2df8a'] #  light blue - blue - green
# color blind friendly: 8 colours for line plots (from https://rgblind.com/blog/color-blindness-friendly-chart-colors)
# — dark purple — light blue — teal — dark green — olive — pale yellow — muted red — purple
col3 = ['#332288','#88CCEE','#44AA99','#117733','#999933','#DDCC77','#CC6677','#AA4499']
# color blind friendly: 4 colours based on Okabe and Ito, 2008
# - Blue - Orange - Green - purple
col4 = ["#0072B2","#E69F00","#009E73","#CC79A7"]

#################################
# DERIVED INPUT
#################################
### Ozone
if selected_species.startswith("Ozone"):
    if l_subset_lats and sum(selected_lats) == 0:
        # Set plotting and histogram variables
        xplot= [0,150] ;maxdensity=0.06 ; maxdensity_all=0.04
    else:
        xplot= [0,180] ;maxdensity=0.04 ; maxdensity_all=0.015
    # overwrite range of x plot in histograms and vertical profile
    if xplot1 is not None:
        xplot[1]=xplot1
    # other variables
    vscale=y2r ; vlevs=[x*15-5 for x in lin_lev] ;binsize=3 ; l_use_log=False ; binstart=0 ; binend=xplot[1]*1.2
    vscale_diff=b2r ; vlevs_diff=diff_lev
### NOx    
if selected_species.startswith("NOx"):
    if l_subset_lats and sum(selected_lats) == 0:
        xplot= [0,150] ;maxdensity=0.09 ; maxdensity_all=0.03
    else:
        xplot= [0,150] ;maxdensity=0.09 ; maxdensity_all=0.02
    # overwrite range of x plot in histograms and vertical profile
    if xplot1 is not None:
        xplot[1]=xplot1
    # other variables
    vscale=p2m ;vlevs=log_lev_nox ;binsize=5 ; l_use_log=True ; binstart=0 ; binend=xplot[1]*2
    vscale_diff=g2m ; vlevs_diff=diff_lev
### CO
if selected_species.startswith("CO"):
    xplot= [0,200] ;vscale=w2r ;vlevs=[x*15+10 for x in lin_lev] ;binsize=3 ;maxdensity=0.09 ;binstart=0 
    # other variables
    binend=xplot[1]*2

if l_subset_alts:
    max_altitude=selected_alts[1]
else:
    max_altitude=16

if l_v_stacked_hist:
    l_plot_one_hist=False ; l_plot_stacked_hist=True ; band_size = 1  
else:
    l_plot_one_hist=True ; l_plot_stacked_hist=False ; l_plot_VP=False ; band_size = selected_alts[1] - selected_alts[0] 


############################################################################
# DATASET INPUT
############################################################################
source=[None]*20; vlabel=[None]*20; var=[None]*20 
vunits=[None]*20; vfactor=[None]*20
vcol=[None]*20; vline=[None]*20; vpos=[None]*20; l_ungridded=[None]*20; vmin=[None]*20 ; vmax=[None]*20
# vertical coordinate, mean profile, standard deviation, standard error
pz=[None]*20 ; vp=[None]*20; sd=[None]*20 ; se=[None]*20 ; cv=[None]*20 ; q25=[None]*20 ; q50=[None]*20 ; q75=[None]*20 
vdata=[None]*20
pdf=[None]*20

# 0.
source[0]='FAAM'; vlabel[0]='FAAM'
if selected_species == 'Ozone':
    var[0]='O3' ; vunits[0]=' (ppbv)' ; vfactor[0]=1. ; vmin[0]=0 ; vmax[0]=None
if selected_species == 'NOx':
    var[0]='NOx' ; vunits[0]=' (pptv)' ; vfactor[0]=1. ; vmin[0]=0 ; vmax[0]=None
vcol[0]='#4d4d4d' ; vline[0]='-'
vcol[0]='#1a1a1a'
l_ungridded[0]=True 

# 1.
source[1]='ATom'; vlabel[1]='ATom'
if selected_species == 'Ozone':
    var[1]='O3' ; vunits[1]=' (ppbv)' ; vfactor[1]=1. ; vmin[1]=0
if selected_species == 'NOx':
    var[1]='NOx'         ; vunits[1]=' (pptv)' ; vfactor[1]=1.e3 ; vmin[1]=0
#var[1]='co_picarro' ; vunits[1]=' (ppbv)' ; vfactor[1]=1. ; vmin[1]=0
#var[1]='no'         ; vunits[1]=' (ppbv)' ; vfactor[1]=1. ; vmin[1]=0
#var[1]='no2'         ; vunits[1]=' (ppbv)' ; vfactor[1]=1. ; vmin[1]=0
vcol[1]='#1a1a1a'; vline[1]='-'
l_ungridded[1]=True 

# 2.
source[2]='IAGOS'; vlabel[2]='IAGOS'
if selected_species == 'Ozone':
    var[2]='_O3_masked'  ; vunits[2]=' (ppbv)' ; vfactor[2]=1. ;vmin[2]=None ;vmax[2]=None
if selected_species == 'Ozone_NOx_colocated':
    var[2]='_O3_NOx_colocated'  ; vunits[2]=' (ppbv)' ; vfactor[2]=1. ;vmin[2]=None ;vmax[2]=None
if selected_species == 'Ozone_CO_masked':
    var[2]='_O3_CO_masked'  ; vunits[2]=' (ppbv)' ; vfactor[2]=1. ;vmin[2]=None ;vmax[2]=None
if selected_species == 'NOx':
    var[2]='_NOx_masked' ; vunits[2]=' (pptv)' ; vfactor[2]=1.e3 ;vmin[2]=0. 
if selected_species == 'NOx_ozone_colocated':
    var[2]='_NOx_O3_colocated' ; vunits[2]=' (pptv)' ; vfactor[2]=1.e3 ;vmin[2]=0.
if selected_species == 'NOx_CO_masked':
    var[2]='_NOx_CO_masked' ; vunits[2]=' (pptv)' ; vfactor[2]=1.e3 ;vmin[2]=0.   
vcol[2]='#878787' ; vline[2]='-'
l_ungridded[2]=True

# 3.
source[3]='cq670'; vlabel[3]='1*LiNOx'
if selected_species.startswith("Ozone"):
    var[3]='34001'  ; vunits[3]=' (ppbv)' ; vfactor[3]=1.e9/1.657 ;vmin[3]=0 ;vmax[3]=None
if selected_species.startswith("NOx"):
    var[3]='_NOx' ; vunits[3]=' (pptv)' ; vfactor[3]=1. ;vmin[3]=0.
vline[3]='-' ; vcol[3]=col4[3]
l_ungridded[3]=True

# 4.
source[4]='cs474'; vlabel[4]='0.75*LiNOx'
if selected_species.startswith("Ozone"):
    var[4]='34001'  ; vunits[4]=' (ppbv)' ; vfactor[4]=1.e9/1.657 ;vmin[4]=0 ;vmax[4]=None
if selected_species.startswith("NOx"):
    var[4]='_NOx' ; vunits[4]=' (pptv)' ; vfactor[4]=1. ;vmin[4]=0.
vline[4]='-' ; vcol[4]=col4[1]
l_ungridded[4]=True

# 5.
source[5]='cu147'; vlabel[5]='0.5*LiNOx'
if selected_species.startswith("Ozone"):
    var[5]='34001'  ; vunits[5]=' (ppbv)' ; vfactor[5]=1.e9/1.657 ;vmin[5]=0 ;vmax[5]=None
if selected_species.startswith("NOx"):
    var[5]='_NOx' ; vunits[5]=' (pptv)' ; vfactor[5]=1. ;vmin[5]=0.
vline[5]='-' ; vcol[5]=col4[0]
l_ungridded[5]=True

# 6.
source[6]='cu149'; vlabel[6]='0.25*LiNOx'
if selected_species.startswith("Ozone"):
    var[6]='34001'  ; vunits[6]=' (ppbv)' ; vfactor[6]=1.e9/1.657 ;vmin[6]=0 ;vmax[6]=None
if selected_species.startswith("NOx"):
    var[6]='_NOx' ; vunits[6]=' (pptv)' ; vfactor[6]=1. ;vmin[6]=0.
vline[6]='-' ; vcol[6]=col4[2]
l_ungridded[6]=True

# 7.
source[7]='dy751'; vlabel[7]='CS-ZANE'
if selected_species.startswith("Ozone"):
    var[7]='34001'  ; vunits[7]=' (ppbv)' ; vfactor[7]=1.e9/1.657 ;vmin[7]=0 ;vmax[7]=None
if selected_species.startswith("NOx"):
    var[7]='_NOx' ; vunits[7]=' (pptv)' ; vfactor[7]=1. ;vmin[7]=0.
vcol[7]='#d95f02' ; vline[7]='--'
l_ungridded[7]=True

# 8.
source[8]='dz840'; vlabel[8]='CS-GAIA'
if selected_species.startswith("Ozone"):
    var[8]='34001'  ; vunits[8]=' (ppbv)' ; vfactor[8]=1.e9/1.657 ;vmin[8]=0 ;vmax[8]=None
if selected_species.startswith("NOx"):
    var[8]='_NOx' ; vunits[8]=' (pptv)' ; vfactor[8]=1. ;vmin[8]=0.
vcol[8]='#7570b3' ; vline[8]='--'
l_ungridded[8]=True
###############################################################################


# Create Plot title for map plot
plot_title = 'Vertical '+selected_species+' profile'
plot_title_map = selected_species
outfile='VP_'+selected_species

# Select times
if l_subset_time:
    time_spec=str(start_t[0:4])+'_'+str(end_t[0:4])
    plot_title=plot_title+' ('+str(start_t[0:5])+str(end_t[0:4])+')'
    plot_title_map=plot_title_map+' ('+str(start_t[0:5])+str(end_t[0:4])+')'
    outfile=outfile+'_'+time_spec
    print("Subsetting times "+time_spec)

# Select latitudes    
if l_subset_lats:
    lat_spec=str(selected_lats[0])+'-'+str(selected_lats[1])
    plot_title=plot_title + ' [lats='+ lat_spec+']'
    plot_title_map=plot_title_map + ' [lats='+ lat_spec+']'
    outfile=outfile+'_'+lat_spec
    print("Subsetting latitudes "+lat_spec)

# Select longitudes
if l_subset_longs:
    lon_spec=str(selected_longs[0])+'-'+str(selected_longs[1])
    plot_title=plot_title + ' [longs='+ lon_spec+']'
    plot_title_map=plot_title_map + ' [longs='+ lon_spec+']'
    outfile=outfile+'_'+lon_spec
    print("Subsetting longitudes "+lon_spec)

# Select altitudes
if l_subset_alts:
    alt_spec=str(selected_alts[0])+'-'+str(selected_alts[1])
    plot_title_map=plot_title_map + ' [z='+ alt_spec+']'
    outfile=outfile+'_'+alt_spec
    print("Subsetting altitudes "+alt_spec)

# Define filename for map plot
if l_mapdiff:
    outfile_map='MAP_DIFF_'+outfile[3:]
else:
    outfile_map='MAP_'+outfile[3:]

# Define filename for stacked histogram plot
outfile_pdf='PDF_'+outfile[3:]

# Define filename for violine plot
outfile_vio='VIO_'+outfile[3:]

################### LOOP THROUGH DATASETS #####################################
# Initialise source name variable for plot filename
filename_source=''
# Loop through all selected variables and Read, Process + Plot data
for nn in range(len(select_source)):
    n=select_source[nn]

    # Update output file names (and title for map plot)
    outfile=outfile+'_'+source[n]
    outmap=outfile_map+'_'+source[n]
    outpdf=outfile_pdf+'_'+source[n]
    title_pdf=plot_title_map
    if l_mapdiff and n not in [0,1,2]:
        title_map=vlabel[n]+' - '+vlabel[select_source[0]] + ' '+plot_title_map
    title_map=vlabel[n]+' '+plot_title_map

    # READ DATA
    # Define input filename and read input file
    infile = sorted(glob.glob(inputdir+'*'+source[n]+'*'+var[n]+'*.nc'))
    #infile=inputdir+'*'+source[n]+'*'+var[n]+'*.nc'
    t0=time.time()
    #rdata=pickle.load(open(infile, "rb"))
    rdata=cf.read(infile)
    rdata=rdata.concatenate()
    t1=time.time()
    print(f'Reading data from {infile[0]} takes {t1 - t0:.1f} seconds')  

    # DEAL WITH MULTIPLE TIMES
    t0=time.time()
    has_T = rdata.coord('T', default=None) is not None
    if has_T and len(rdata.coord('T').array) > 1:    

	    # Extract data for selected times (if required)
        # Subsetting time is best done with cf (but lat, lon and alt are quicker with numpy array (done later)
        if l_subset_time:
            rdata = rdata.subspace(T=cf.wi(cf.dt(start_t), cf.dt(end_t)))
    
        # For gridded data, calculate time mean over time
        if not l_ungridded[n]:
            # Multiannual mean using cf collapse
            rdata = rdata.collapse('mean', 'T').squeeze()

    # Apply conversion factors
    rdata=rdata * vfactor[n]
    
    # Remove values below a set minimum 
    if vmin[n] is not None:
        rdata=rdata.where(rdata.array <= vmin[n], cf.masked)
    # Remove values above a set maximum
    if vmax[n] is not None:
        rdata=rdata.where(rdata.array >= vmax[n], cf.masked)
    # Remove 5% of outliers (belove/above the 2.5th/97.5th %iles)
    #low,high=np.percentile(rdata.array.compressed(), [2.5, 97.5])
    #rdata=rdata.where(rdata.array <= low, cf.masked)
    #rdata=rdata.where(rdata.array >= high, cf.masked)

    # Remove nans by adding mask instead
    rdata = rdata.where(np.isnan(rdata.array), cf.masked)

    if n == 0 or n == 1 or n == 2:
        obs_mask=rdata.array.mask.copy()

    if 'obs_mask' in locals():
        rdata[obs_mask]=cf.masked
        #rdata.coordinate('latitude').array  #MRR?
        #note this masks the array part but not the coords! might not make a difference. Now masked below
    else:
        nan_mask = np.isnan(rdata.array.data)
        rdata[nan_mask]=cf.masked

    # Extract data and coordinates as numpy arrays and apply mask
    lat=rdata.coordinate('latitude').array
    lon=rdata.coordinate('longitude').array
    alt=rdata.coordinate('altitude').array
    tim=rdata.coordinate('time').array
    ndata = rdata.array
    if 'obs_mask' in locals():
        lat=ma.masked_array(lat, mask=obs_mask)
        lon=ma.masked_array(lon, mask=obs_mask)
        alt=ma.masked_array(alt, mask=obs_mask)
        tim=ma.masked_array(tim, mask=obs_mask)

    # Subspace data for selected longitudes (if required)
    if l_subset_longs:
        idx=(lon >= selected_longs[0]) & (lon <= selected_longs[1])
        # Apply to all arrays
        lat=lat[idx]
        lon=lon[idx]
        alt=alt[idx]
        tim=tim[idx]
        ndata=ndata[idx]

    # Subspace data for selected latitudes (if required)
    if l_subset_lats:
        idx=(lat >= selected_lats[0]) & (lat <= selected_lats[1])
        # Apply to all arrays
        lat=lat[idx]
        lon=lon[idx]
        alt=alt[idx]
        tim=tim[idx]
        ndata=ndata[idx]

    # Subspace data for selected altitudes (if required)
    if l_subset_alts:
        idx=(alt >= selected_alts[0]*1e3) & (alt <= selected_alts[1]*1e3)
        # Apply to all arrays
        lat=lat[idx]
        lon=lon[idx]
        alt=alt[idx]
        tim=tim[idx]
        ndata=ndata[idx]

    if n in [0,1,2]:
        # Save obs data for diff_plots
        obs=ndata


    t1=time.time()
    print(f'numpy subspace takes {t1 - t0:.1f} seconds')

    #################################################################################################
    # MAP PLOT FOR DATASET n
    # Stop interactive display of the figure
    matplotlib.use('Agg')  # Use a non-GUI backend

    # Define figure and size
    fig = plt.figure(figsize=(8, 11))
    # Define Axes (ax1) and choose cartopy projection for map 
    ax1 = plt.axes(projection=ccrs.EqualEarth(central_longitude=300))
    #ax1 = plt.axes(projection=ccrs.PlateCarree(central_longitude=300))
    
    # Add cartopy features
    if selected_species == 'Ozone':
        ax1.add_feature(cartopy.feature.OCEAN)#, color='#96C5BC')
    else:
        ax1.add_feature(cartopy.feature.OCEAN)

    ax1.add_feature(cartopy.feature.LAND, color='grey')    # optional: edgecolor='black'
    # Or add bluemarble background
    #ax1.bluemarble()
    # Or add stock image
    #ax1.stock_img()
    # Add coastlines
    ax1.coastlines(resolution=coastline_res)  # coastline resolution options are '110m', '50m', '10m'
    # Define region to plot as [lon1,lon2,lat1,lat2] (default=global plot)
    #ax1.set_extent(plot_region, crs=ccrs.PlateCarree())
    ax1.set_global()
    # Set title for the plot
    ax1.set_title(title_map)
    # Plot gridlines and grid labels (choose color and style of gridlines)
    gl=ax1.gridlines(draw_labels=True,color='grey',linestyle='--')
    gl.top_labels = False
    gl.right_labels = False

    # Set levels and choose color scale
    if l_mapdiff and n not in [0,1,2]:
        mylev=vlevs_diff
        clrmap = matplotlib.colors.ListedColormap(vscale_diff)
        mydata = ndata - obs
    else:
        mylev=vlevs
        clrmap = matplotlib.colors.ListedColormap(vscale)
        mydata = ndata

# get discrete colormap
    norm = matplotlib.colors.BoundaryNorm(mylev, clrmap.N, extend='both')

    # Add data
    ax1.scatter(lon, lat, c=mydata, norm=norm,cmap=clrmap, s=1.5,transform=ccrs.PlateCarree() )
    # Get position/size of plot and work out position/size of colorbar relative to plot
    pos1 = ax1.get_position()
    pos2 = [pos1.x0 + 0.025, pos1.y0 - 0.04,  pos1.width -0.025*2, 0.015]

    if l_extra_label:
        ax1.text(-0.05, 1.05,extra_label,transform=ax1.transAxes,ha="left", va="top",fontsize=24)


    #add colorbar as a separate axes
    ax2 = fig.add_axes(pos2)
    cb2 = matplotlib.colorbar.ColorbarBase(ax2, cmap=clrmap,
                                norm=norm,
                                orientation='horizontal')

    cb2.set_label(selected_species + vunits[n])

    if l_plot_map:
        plt.savefig(outdir+outmap+'.png',dpi=300,bbox_inches='tight')
    #    plt.savefig(outdir+"SVG/"+outmap+'.svg',bbox_inches='tight')
    #################################################################################################

    # Create mean vertical profile
    if l_ungridded[n]:
         n_lev=round(max_altitude/band_size)
         if l_subset_alts:
             n_lev=round((selected_alts[1]-selected_alts[0])/band_size)

         # Define local variables (specfic to data source)
         vdatan=[np.nan]*n_lev
         pzn=[np.nan]* n_lev ; vpn=[np.nan]*n_lev
         #stdn=[None]*n_lev ; cvn=[None]*n_lev 
         q25n=[np.nan]*n_lev ;q50n=[np.nan]*n_lev ; q75n =[np.nan]*n_lev
         pdfn=[np.nan]*n_lev
        
         # Loop to create vertical profile by calculating mean of all points in a vertical band
         for z in range(n_lev):
             t0=time.time()
             print(f'Level {z}')
             lower=z*band_size*1000
             upper=(z+1)*band_size*1000
             if l_subset_alts:
                 lower=selected_alts[0]*1e3+lower
                 upper=selected_alts[0]*1e3+upper

             # Find index for all altitudes in the band
             #zcoord=rdata.coordinate('altitude').array
             select_alt = (alt >= lower) & (alt <= upper)
             
             # Check that there are points within the band
             if select_alt.any():
                 npoints=select_alt.sum()
                 rdata_band=ndata[select_alt]
                 
                 # calculate probability density
                 hbins = np.arange(binstart, binend + binsize, binsize)
                 pdfn[z], bin_edges = np.histogram(rdata_band.compressed(), bins=hbins, density=True)
                 # calculate number of populated bins (excluding bins with population less than 10% of max populated bin)
###                 #nbins=sum(pdfn[z]> max(pdfn[z])*0.10)
                 # calculate number of populated bins
                 nbins=sum(pdfn[z]> 0.0)

                 # Only consider this altitude band if the number of data points is
                 # at least 5-10 times the number of populated bins for this altitude (this ensures statistics are robust)  
                 if selected_species == 'Ozone':
                     if select_source[0] == 1:
                         significant = 100 #5 *nbins # for ATom
                     if select_source[0] == 0:
                         significant = 3500 #4000  # for FAAM
                 if selected_species == 'NOx':
                     if select_source[0] == 1:
                         significant = 50 # for ATom
                     if select_source[0] == 0:
                         significant = 5 *nbins #200  # for FAAM

                 if rdata_band.count() > significant:    
                     vdatan[z]=rdata_band
                     pzn[z]=(z*band_size + (z+1)*band_size)/2.
                     vpn[z]=np.ma.mean(rdata_band)
                     #stdn[z]=np.ma.std(rdata_band)
                     #cvn[z_band]=stdn[z]/vpn[z]
                     q25n[z], q50n[z], q75n[z] = np.percentile(rdata_band.compressed(), [25, 50, 75])
                     t1=time.time()
                     print(f"Elapsed time to process {npoints}: {t1 - t0:.1f} seconds"," with ",rdata_band.count()," non-masked points")
         vdata[n]=[x for x in vdatan]
         pz[n]=[x for x in pzn]
         if l_subset_alts:
             pz[n]=[x+selected_alts[0] if (x is not None) else None for x in pz[n] ]
         vp[n]=[x for x in vpn]
         #sd[n]=[x for x in stdn if x is not None]
         #se[n]=[x for x in stderr if x is not None]
         #cv[n]=[x for x in cvn if x is not None]
         q25[n]=[x for x in q25n]
         q50[n]=[x for x in q50n]
         q75[n]=[x for x in q75n]
         pdf[n]=[x for x in pdfn] 

    else:
        if source[n] == 'BS_v3.4.1':
            pz[n] = rdata.dimension_coordinate('Z').array
            vp[n] = rdata.collapse('mean', 'Y').squeeze().array
        else:
            pz[n] = rdata.domain_anc("id%UM_atmosphere_hybrid_height_coordinate_a").array/1000
            rdata = rdata.collapse('mean', 'X').squeeze()
            vp[n] = rdata.collapse('mean', 'Y').squeeze().array


    #################################################################################################
    # PLOT VERTICALLY STACKED HISTOGRAMS (ONE DATASET AT A TIME)
    # Define figure and size
    
    if len(pz[n]) > 1:
        fig_size=(6,8)
    else:
        fig_size=(6,6)

    fig, axes = plt.subplots(nrows=len(pz[n]), ncols=1, figsize=fig_size, sharex=True)

    if len(pz[n]) == 1:
        subp = np.array([axes, axes], dtype=object)
    else:
        subp = axes

    hbins = np.arange(binstart, binend + binsize, binsize)
    hdata=vdata[n] ; z=0
    for ax, z in zip(subp[::-1], range(len(pz[n]))):
        label=str(pz[n][z])+'km'
        if len(pz[n]) == 1:
                label=str(selected_alts[0])+'-'+str(selected_alts[1])+'km'
        if hdata[z] is not np.nan:
            # Plot histogram
            pdf_temp=ax.hist(hdata[z].compressed(),bins=hbins,density=True,alpha=0.4,facecolor=vcol[n],label=label+' ('+str(hdata[z].count())+' points)')# edgecolor=vcol[n],linewidth=1)
            #ax.stairs(pdf[n],hbins,fill=True,edgecolor=vcol[n],alpha=0.4,facecolor=vcol[n],label=label)
#            # Overplot mean value
            mean_val = np.nanmean(hdata[z])
#            ax.axvline(mean_val,color='k',linestyle=vline[n],linewidth=1.5)
            # Overplot median value and interquartile range
###            if n == 1:
###                # Remove nan first (e.g. ATom)
###                hdata[z] = hdata[z][~np.isnan(hdata[z].compressed())]
            median_val = np.percentile(hdata[z].compressed(), [50])
            p25_val = np.percentile(hdata[z].compressed(), [25])
            p75_val = np.percentile(hdata[z].compressed(), [75])
            ax.axvline(median_val,color=vcol[n],linestyle='-',linewidth=2)
            ax.axvline(p25_val,color=vcol[n],linestyle=':',linewidth=1.5)
            ax.axvline(p75_val,color=vcol[n],linestyle=':',linewidth=1.5)
            # Find y limit
            #maxdensity=max(pdf_temp[0])+0.1*max(pdf_temp[0]); calculate ylim interactively
            print(z,pz[n][z],"MEAN=",mean_val,"MEDIAN=",median_val)

        ax.legend(loc='upper right',fontsize=10)

        if selected_species.startswith("NOx"):
            # NOx settings: -------------------
            ax.set_ylim(1.1e-3, maxdensity)
            ax.set_ylabel("")
            ax.tick_params(axis='y', labelsize=4)
            #ax.set_yticks([]) #MRR use this line if you want to remove y ticks
            if l_use_log:
                # If using a log scale (and want to remove y values), use the 3 line below
                ax.set_yscale('log')
                #ax.yaxis.set_major_locator(NullLocator())
                #ax.yaxis.set_minor_locator(NullLocator())
                ax.tick_params(axis='y', labelsize=6)


        if selected_species.startswith("Ozone") or selected_species.startswith("CO"):
            # O3 and CO settings: -------------------
            ax.set_ylim(1e-3, maxdensity)
            ax.set_ylabel("")#, fontsize=8)
            ax.tick_params(axis='y', labelsize=4) #MRR was commented out
            #ax.set_yticks([]) #MRR this was uncommented
            #ax.grid(True)
            if l_use_log:
                # If using a log scale (and want to remove y values), use the 3 line below
                ax.set_yscale('log')
                ax.yaxis.set_major_locator(NullLocator())
                ax.yaxis.set_minor_locator(NullLocator())
                ax.tick_params(axis='y', labelsize=6)

    # Hide x tick labels on all but bottom axis
    if len(pz[n]) > 1:
        for ax in subp[:-1]:
            ax.tick_params(labelbottom=False)

    # Common x-axis settings
    # Set logarithmic scale and formatting of axies labels
    # ax.set_xscale('log')
    # ax.xaxis.set_major_formatter(ScalarFormatter())
    
    # ---------------------
    subp[-1].set_xlim(1, binend)
    ax.xaxis.set_major_formatter(ScalarFormatter())

    subp[-1].set_xlabel(vlabel[n] + ' '+ selected_species +vunits[n])

    # Optional y-axis label for the whole figure
    fig.supylabel("Probability Density - "+vlabel[n]+' '+selected_species,fontsize=12,x=0.05) #0.075, 0.1, 0.05
   
    # Add title at the top of the page
    fig.suptitle(title_pdf,fontsize=10,y=0.90) #0.98, 0.95

    # Contiguous plots (top-bottom)
    fig.subplots_adjust(hspace=0)
  
    if l_plot_hist and l_plot_stacked_hist:
        plt.savefig(outdir+outpdf+'_stacked.png', dpi=300, bbox_inches='tight')
        #plt.savefig(outdir+"SVG/"+outpdf+'_stacked.svg', bbox_inches='tight')
   
    #################################################################################################

# PREPARE FOR PLOTTING MEAN VERTICAL PROFILES FOR ALL DATASETS
# Stop interactive display of the figure
matplotlib.use('Agg')  # Use a non-GUI backend
# Define figure and size
fig = plt.figure(figsize=(6, 6))
ax1=fig.add_subplot(1, 1, 1)

for nn in range(len(select_source)):
    n=select_source[nn]

    if l_errorbars:
        lower_val = np.array([i - j if i is not None else np.nan for i, j in zip(q50[n], q25[n])])
        upper_val = np.array([i - j if i is not None else np.nan for i, j in zip(q75[n], q50[n])])
        iqr=np.array([lower_val, upper_val])
        
        if l_all_shading:
            ax1.fill_betweenx(pz[n],q25[n],q75[n],alpha=0.2, color=vcol[n], edgecolor=None)
        else:
            if source[n] == 'BS_v3.4.1' or source[n] == 'FAAM' or source[n] == 'ATom' or source[n] == 'IAGOS':
#                ax1.errorbar(vp[n],pz[n],xerr=iqr,capsize=4,color=vcol[n])
                ax1.errorbar(q50[n],pz[n],xerr=iqr,capsize=4,color=vcol[n])
                #ax1.plot(np.array(q25[n]),pz[n],linestyle=':',color=vcol[n])
                #ax1.plot(np.array(q75[n]),pz[n],linestyle=':',color=vcol[n])
                # save iqr for later
                obs_iqr = iqr.copy()
            else:
                ax1.fill_betweenx(pz[n],q25[n],q75[n],alpha=0.2, color=vcol[n], edgecolor=None)

    if l_marker:
#        # Mean
#        ax1.plot(vp[n],pz[n], marker='o',markersize=5,linestyle=vline[n],color=vcol[n],label=vlabel[n]+' mean')
        # Median
        ax1.plot(q50[n],pz[n], marker='o',markersize=5,linestyle=vline[n],color=vcol[n],label=vlabel[n])
    else:
#        # Mean
#        ax1.plot(vp[n],pz[n], vline[n], color=vcol[n],linewidth=2.0,label=vlabel[n])
        # Median
        ax1.plot(q50[n],pz[n], vline[n], color=vcol[n],linewidth=2.0,label=vlabel[n])

# replot obs on top
if select_source[0] in [0,1,2]:
    o=select_source[0]
    ax1.plot(q50[o],pz[o], vline[o], color=vcol[o],linewidth=2.0)
    ax1.errorbar(q50[o],pz[o],xerr=obs_iqr,capsize=4,color=vcol[o])

#ax1.set_xscale('log')
ax1.set_xlim(xplot[0],xplot[1])
ax1.set_ylim(yplot[0],yplot[1])
# 
if l_add_legend:
    ax1.legend(loc="lower right", title="")
ax1.set_xlabel(selected_species + vunits[n])
ax1.set_ylabel('Height (km)')

if l_extra_label:
    ax1.text(0.02, 0.98,extra_label,transform=ax1.transAxes,ha="left", va="top",fontsize=24)
else:
    ax1.set_title(plot_title)

if l_plot_VP:
    plt.savefig(outdir+outfile+'.png',dpi=300,bbox_inches='tight')
    #plt.savefig(outdir+"SVG/"+outfile+'.svg',bbox_inches='tight')


#################################################################################################

# PLOTTING HISTOGRAMS FOR ALL DATASETS

if l_plot_hist and l_plot_one_hist:
    # Stop interactive display of the figure
    matplotlib.use('Agg')  # Use a non-GUI backend

    # Define figure and size
    fig = plt.figure(figsize=(6, 6))

    ax1=fig.add_subplot(1, 1, 1)

    hbins = np.arange(binstart, binend + binsize, binsize)    
    for nn in range(len(select_source)):
        n=select_source[nn]
        if n == 0 or n == 1 or n == 2:
            pdf_obs, bin_edges = np.histogram(vdata[n][0].compressed(), bins=hbins, density=True)
            ax1.stairs(pdf_obs,hbins,fill=True,edgecolor=vcol[n],alpha=0.4,facecolor=vcol[n],label=vlabel[n])
            #pdf_obs=pdf[n]
        else:
            pdf_model, bin_edges = np.histogram(vdata[n][0].compressed(), bins=hbins, density=True)
            if "pdf_obs" in locals():
                overlap = np.sum(np.minimum(pdf_obs, pdf_model)* np.diff(hbins))
                add_label = f"(overlap={overlap:.2f})"
                data_model=vdata[n][0].compressed()
                data_model=data_model[~np.isnan(data_model)]
            else:
                add_label = ""
            
            ax1.stairs(pdf_model,hbins,edgecolor=vcol[n],linestyle=vline[n],label=vlabel[n]+" "+add_label)

    ax1.set_xlim(xplot[0],xplot[1])
    ax1.set_ylim(1e-3, maxdensity_all)

    ax1.legend(loc="upper right", title="")
    ax1.set_title(title_pdf)
    ax1.set_xlabel(selected_species + vunits[n])
    ax1.set_ylabel("Probability Density Function",fontsize=12,x=0.05)
    
    plt.savefig(outdir+outfile_pdf+'_all.png',dpi=300,bbox_inches='tight')
    #plt.savefig(outdir+"SVG/"+outfile_pdf+'_all.svg',bbox_inches='tight')


#################################################################################################
if l_plot_one_hist:

    # VIOLIN PLOT FOR ALL DATASETS

    fig = plt.figure(figsize=(8, 6))
    ax1 = fig.add_subplot(1, 1, 1)
    hbins = np.arange(binstart, binend + binsize, binsize)

    # Store data for the violin plot
    violin_data = []
    violin_labels = []
    violin_overlap = []
    violin_colours = []
    violin_lines = []
    # Store statistics
    stats = []

    # ------------------------------------------------------------
    # First find the observed data

    obs_data = None

    for nn in range(len(select_source)):

        n = select_source[nn]

        data = vdata[n][0].compressed()
        data = data[~np.isnan(data)]

        if n == 0 or n == 1 or n == 2:
            obs_data = data
            violin_data.append(data)
            violin_labels.append(vlabel[n])
            violin_colours.append(vcol[n])
            violin_lines.append(vline[n])

    # Now process the model data

    for nn in range(len(select_source)):
        n = select_source[nn]
        if n == 0 or n == 1 or n == 2:
            continue

        data_model = vdata[n][0].compressed()
        data_model = data_model[~np.isnan(data_model)]

        # Calculate overlap coefficient
        if obs_data is not None:

            pdf_obs, bin_edges = np.histogram(obs_data,bins=hbins,density=True)

            pdf_model, bin_edges = np.histogram(data_model,bins=hbins,density=True)

            overlap = np.sum(np.minimum(pdf_obs, pdf_model) * np.diff(hbins))

            add_label = f"(Overlap={overlap:.2f})"
            
        else:
            add_label = ""

        violin_data.append(data_model)
        violin_labels.append(vlabel[n])
#        violin_labels.append(vlabel[n] + "\n" + add_label)
        violin_overlap.append(f"{overlap:.2f}") 
        violin_colours.append(vcol[n])
        violin_lines.append(vline[n])

    # ------------------------------------------------------------
    # Calculate statistics for each distribution
    # ------------------------------------------------------------

    for data in violin_data:
    
        q1, median, q3 = np.percentile(data,[25, 50, 75])
        iqr = q3 - q1

        # Adjacent-value limits
        lower_limit = q1 - 1.5 * iqr
        upper_limit = q3 + 1.5 * iqr

        # Actual observations within the limits
        lower_adjacent = np.min(data[data >= lower_limit])

        upper_adjacent = np.max(data[data <= upper_limit])

        stats.append({"q1": q1,"median": median,"q3": q3,"iqr": iqr,"lower": lower_adjacent,"upper": upper_adjacent})

    # ------------------------------------------------------------
    # Make violin plot
    # ------------------------------------------------------------

    positions = np.arange(1, len(violin_data) + 1)

    parts = ax1.violinplot(violin_data,positions=positions,showmeans=False,showmedians=False,showextrema=False)

    # ------------------------------------------------------------
    # Colour violins
    # ------------------------------------------------------------

    for n, body in enumerate(parts["bodies"]):

        body.set_facecolor(violin_colours[n])
        body.set_edgecolor(violin_colours[n])
        body.set_linestyle(violin_lines[n])
        body.set_alpha(0.4)


    # ------------------------------------------------------------
    # Add median, IQR and adjacent values
    # ------------------------------------------------------------

    for pos, stat in zip(positions, stats):

        q1 = stat["q1"]
        median = stat["median"]
        q3 = stat["q3"]
        lower = stat["lower"]
        upper = stat["upper"]

        # IQR
        ax1.vlines(pos,q1,q3,color="black",linewidth=5,zorder=3)

        # Median
        ax1.scatter(pos,median,color="white",s=15,zorder=4)

        # Lower and upper adjacent values
        ax1.vlines(pos,lower,q1,color="black",linewidth=1,zorder=3)

        ax1.vlines(pos,q3,upper,color="black",linewidth=1,zorder=3)

        # Small horizontal caps at adjacent values
        ax1.hlines([lower, upper],pos - 0.08,pos + 0.08,color="black",linewidth=1,zorder=3)

    # ------------------------------------------------------------
    # Axis formatting
    # ------------------------------------------------------------

    ax1.set_xticks(positions)
    ax1.set_xticklabels(violin_labels,rotation=45,ha="right")

    ax1.set_xlim(0.5, len(violin_data) + 0.5)
    ax1.set_ylim(-5, xplot[1]*1.2)

    if l_extra_label:
        ax1.text(-0.06, 1.06,extra_label,transform=ax1.transAxes,ha="left", va="top",fontsize=24)
    else:
        ax1.set_title(title_pdf)

    ax1.text(0.02, 0.95, "  OVERLAP =         "+violin_overlap[0]+
                                    "               "+violin_overlap[1]+
                                    "               "+violin_overlap[2]+
                                    "               "+violin_overlap[3],
         transform=ax1.transAxes,
         ha="left", va="top",
         fontsize=14,
         bbox=dict(boxstyle="round", facecolor="white", edgecolor="gray", alpha=0.5))

    ax1.set_xlabel("")

    ax1.set_ylabel(selected_species + vunits[n],fontsize=12)

    plt.tight_layout()

    plt.savefig(outdir + outfile_vio + "_all.png",dpi=300,bbox_inches="tight")

print(stop)

