import matplotlib
from matplotlib import cm, ticker
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import cartopy
import cartopy.crs as ccrs
from cartopy.mpl.ticker import (LongitudeFormatter, LatitudeFormatter,LatitudeLocator, LongitudeLocator)
import os
import cf
import numpy as np
import numpy.ma as ma
from datetime import datetime
from my_utils import area_km2
def sci_fmt(x, pos):
    mant, exp = f"{x:.0e}".split("e")
    return rf"${int(mant)}\times10^{{{int(exp)}}}$"
#################################
# Colour scales, colour-blind-friendly (from https://colorbrewer2.org/)
# Diverging: blue to red; green to magenta
b2r=['#313695','#4575b4','#74add1','#abd9e9','#e0f3f8','#ffffff','#fee090','#fdae61','#f46d43','#d73027','#a50026']
g2m=['#276419','#4d9221','#7fbc41','#b8e186','#e6f5d0','#ffffff','#fde0ef','#f1b6da','#de77ae','#c51b7d','#8e0152']
# sequential: white to blue; white to purple; yellow to red/brown; pink to magenta; yellow to green
w2b=['#ffffff','#deebf7','#c6dbef','#9ecae1','#6baed6','#4292c6','#2171b5','#08519c','#08306b']
w2p=['#ffffff','#f7fcfd','#e0ecf4','#bfd3e6','#9ebcda','#8c96c6','#8c6bb1','#88419d','#810f7c','#4d004b']
y2r=['#ffffff','#ffffcc','#ffeda0','#fed976','#feb24c','#fd8d3c','#fc4e2a','#e31a1c','#bd0026','#800026']
y2b=['#ffffff','#ffffe5','#fff7bc','#fee391','#fec44f','#fe9929','#ec7014','#cc4c02','#993404','#662506']
p2m=['#ffffff','#fff7f3','#fde0dd','#fcc5c0','#fa9fb5','#f768a1','#dd3497','#ae017e','#7a0177','#49006a']
y2g=['#ffffff','#f7fcb9','#d9f0a3','#addd8e','#78c679','#41ab5d','#238443','#006837','#004529']
#################################
# Values in colour bar
diff_lev=[-20,-15,-10,-5,-1,1,5,10,15,20]
diff_lev=[-25,-20,-15,-10,-5,5,10,15,20,25]
#diff_lev=[-24,-14,-8,-4,-2,2,4,8,14,24]
#diff_lev=[-1,-0.5,-0.1,-0.05,-0.01,0.01,0.05,0.1,0.5,1.]
ratio_lev=[0.10,0.13,0.20,0.40,0.90,1.1,2.5,5.0,7.5,10.0]
exp_lev=[3.e-5,1.e-4,3.e-4,1.e-3,3.e-3,1.e-2,3.e-2,1.e-1] #for N96 resolution
#exp_lev=[1.e-5,3.e-5,1.e-4,3.e-4,1.e-3,3.e-3,1.e-2,3.e-2] #for WGLC resolution
log_lev=[0.003,0.01,0.03,0.1,0.3,1.00,3.0,10.]
lin_lev=[1,2,3,4,5,6,7,8,9]
vscale_norm=y2g
vlevs_norm=exp_lev
#################################
# Outdir
outdir='/gws/ssde/j25a/ukca/vol2/mrrusso/LiNOx_paper/Plots/'
# Select which gridded data to read/plot (see data_source)
select_source=[3,2]
# Select start/end year for analysis
l_timeslice=True ; start_t='2010-1-01' ; end_t='2020-12-31' ; l_seasonal=False
# Select if adding mean or total label (for selected latitudes) at bottom/right of plot
add_label=True; l_label='Total' ; selected_lats=[-90,90] 
# Select to add additional letter label
l_extra_label=True ; extra_label= ['b)','g)','d)','f)']   #['a)','h)','c)','e)']
# Select for difference (0-1)
l_diff = False ; vlev_factor=1
l_ratio= True
############################################################################
############################################################################

source=[None]*20; sourcedir=[None]*20; slabel=[None]*20; var=[None]*20
vunits=[None]*20; vfactor=[None]*20; vunits_integrated=[None]*20; vfactor_integrated=[None]*20
vscale=[None]*20; vlevs=[None]*20; vpos=[None]*20; vslice=[None]*20; l_integrate_vert=[None]*20
vcol=[None]*20; vline=[None]*20

# 0.
source[0]='WGLC'
sourcedir[0]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/WGLC/Timeseries/'
slabel[0]='WGLC ' 
var[0]='Strokes' ; vpos[0]=0 
vunits[0]='Strokes/km2/yr' ; vfactor[0]=365.
vunits_integrated[0]=' billions strokes/yr' ; vfactor_integrated[0]=1e-9
vscale[0]=w2b ; vlevs[0]=log_lev
vslice[0]=[0]   ; l_integrate_vert[0]=False
vcol[0]='black' ; vline[0]='-'

# 1.
source[1]='LISOTDr_N96'
#sourcedir[1]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/LISOTD/High_Res_climatology/'
#sourcedir[1]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/LISOTD/N96/LISOTD_HR_monthly_clim'
sourcedir[1]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/LISOTD_2025/NetCDF/flashrate_N96'
slabel[1]='LIS-OTD '
var[1]='Flashes' ; vpos[1]=0
vunits[1]='Flashes/km2/yr' ; vfactor[1]=1.
vunits_integrated[1]=' billions flashes/yr' ; vfactor_integrated[1]=1e-9
vscale[1]=w2b ; vlevs[1]=log_lev
vslice[1]=[0]   ; l_integrate_vert[1]=False
vcol[1]='black' ; vline[1]='--'

# 2.
source[2]='WGLC_N96'
sourcedir[2]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/WGLC/N96/wglc_timeseries_n96_monthly'
slabel[2]='WGLC '
var[2]='Strokes' ; vpos[2]=0
vunits[2]='Strokes/km2/yr' ; vfactor[2]=365.
vunits_integrated[2]=' billions strokes/yr' ; vfactor_integrated[2]=1e-9
vscale[2]=w2b ; vlevs[2]=log_lev
vslice[2]=[0]   ; l_integrate_vert[2]=False
vcol[2]='black' ; vline[2]='-'


# 3.
source[3]='UKESM1'
sourcedir[3]='/gws/ssde/j25a/ukca/vol2/mrrusso/LiNOx_paper/Data/100LiNOx/Monthly/LiFlashes/'
slabel[3]='UKESM1 '#25% LiNOx '
var[3]='Flashes' ; vpos[3]=0
vunits[3]=' Flashes/km2/yr' ; vfactor[3]=12
vunits_integrated[3]=' billions flashes/yr' ; vfactor_integrated[3]=1e-9
vscale[3]=w2b ; vlevs[3]=log_lev
vslice[3]=[0]   ; l_integrate_vert[3]=False  
vcol[3]="#CC79A7" ; vline[3]='-'

# 4.
source[4]='UKESM1_control'
slabel[4]='UKESM1 cntrl '
sourcedir[4]='/gws/nopw/j04/ukca_vol2/mrrusso/UKESM1/Monthly/TCO/'
#source[4]='UKESM1_025xLiNOx'
#slabel[4]='UKESM1 25% LiNOx '
#sourcedir[4]='/gws/nopw/j04/ukca_vol2/mrrusso/ct554_cu149_25LiNOx/TCO/'
var[4]='TCO' ; vpos[4]=0
vunits[4]=' DU' ; vfactor[4]=1.
vunits_integrated[4]=' DU' ; vfactor_integrated[4]=1.
vscale[4]=y2g ; vlevs[4]=[195+x*15 for x in lin_lev]
vslice[4]=[0]   ; l_integrate_vert[4]=False

# 5.
source[5]='ea034'
sourcedir[5]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/ea034/Monthly/TCO/'
slabel[5]='Adv8 ea034 '
var[5]='TCO' ; vpos[5]=0
vunits[5]=' (DU)' ; vfactor[5]=1.
vunits_integrated[5]=' DU/yr' ; vfactor_integrated[5]=1.
vscale[5]=y2g ; vlevs[5]=[195+x*15 for x in lin_lev]
vslice[5]=[0]   ; l_integrate_vert[5]=False

# 6.
source[6]='eao35'
sourcedir[6]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/ea035/Monthly/TCO/'
slabel[6]='BF + HC0 + Adv8 ea035 '
var[6]='Ozone' ; vpos[6]=0
vunits[6]=' (DU)' ; vfactor[6]=1.
vunits_integrated[6]=' DU/yr' ; vfactor_integrated[6]=1.
vscale[6]=y2g ; vlevs[6]=[195+x*15 for x in lin_lev]
vslice[6]=[0]   ; l_integrate_vert[6]=False

# 7.
source[7]='ea036'
sourcedir[7]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/ea036/Monthly/TCO/'
slabel[7]='BF + HC0 + Adv8 + LNOx4  ea036 '
var[7]='Ozone' ; vpos[7]=0
vunits[7]=' (DU)' ; vfactor[7]=1.
vunits_integrated[7]=' DU/yr' ; vfactor_integrated[7]=1.
vscale[7]=y2g ; vlevs[7]=[195+x*15 for x in lin_lev]
vslice[7]=[0]   ; l_integrate_vert[7]=False

# 8.
source[8]='dz529'
sourcedir[8]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/dz529/Monthly/TCO/'
slabel[8]='CNTRL dz529 '
var[8]='TCO' ; vpos[8]=0
vunits[8]=' (DU)' ; vfactor[8]=1.
vunits_integrated[8]=' DU' ; vfactor_integrated[8]=1.
vscale[8]=y2g ; vlevs[8]=[195+x*15 for x in lin_lev]
vslice[8]=[0]   ; l_integrate_vert[8]=False

# 9.
source[9]='dz588'
sourcedir[9]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/dz588/Monthly/TCO/'
slabel[9]='BugFix dz588 '
var[9]='TCO' ; vpos[9]=0
vunits[9]=' (DU)' ; vfactor[9]=1.
vunits_integrated[9]=' DU/yr' ; vfactor_integrated[9]=1.
vscale[9]=y2g ; vlevs[9]=[195+x*15 for x in lin_lev]   #[x*0.5 for x in lin_lev]
vslice[9]=[0]   ; l_integrate_vert[9]=False

# 10.
source[10]='dz590'
sourcedir[10]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/dz590/Monthly/TCO/'
slabel[10]='BugFix + HetConf0 dz590 '
var[10]='TCO' ; vpos[10]=0
vunits[10]=' (DU)' ; vfactor[10]=1.
vunits_integrated[10]=' DU/yr' ; vfactor_integrated[10]=1.
vscale[10]=y2g ; vlevs[10]=[195+x*15 for x in lin_lev]   #[x*0.5 for x in lin_lev]
vslice[10]=[0]   ; l_integrate_vert[10]=False

# 11.
source[11]='dz874'
sourcedir[11]='/gws/nopw/j04/vision/mrrusso/UKESM2/Data/dz874/Monthly/TCO/'
slabel[11]='HetConf0 dz874 '
var[11]='TCO' ; vpos[11]=0
vunits[11]=' (DU)' ; vfactor[11]=1.
vunits_integrated[11]=' DU/yr' ; vfactor_integrated[11]=1.
vscale[11]=y2g ; vlevs[11]=[195+x*15 for x in lin_lev]
vslice[11]=[0]   ; l_integrate_vert[11]=False

# 12.
source[12]='du013'
#sourcedir[12]='/gws/nopw/j04/ukca_vol2/2025-07-ukesm-eval/model_output/u-dr061/2005_2014_O3/u-dr061_upm.pp'
sourcedir[12]='/gws/nopw/j04/vision/mrrusso/UKESM1.3/Data/du013/Monthly/TCO/'
slabel[12]='control du013 '
var[12]='TCO' ; vpos[12]=0
vunits[12]=' (DU)' ; vfactor[12]=1.
vunits_integrated[12]=' DU/yr' ; vfactor_integrated[12]=1.
vscale[12]=y2g ; vlevs[12]=[195+x*15 for x in lin_lev]   #[x*0.5 for x in lin_lev]
vslice[12]=[0]   ; l_integrate_vert[12]=False


# 13.
source[13]='dw467'
#sourcedir[13]='/gws/nopw/j04/ukca_vol2/2025-07-ukesm-eval/model_output/u-dr226/2005_2014_O3/u-dr226_upm.pp'
sourcedir[13]='/gws/nopw/j04/vision/mrrusso/UKESM1.3/Data/dw467/Monthly/TCO/'
slabel[13]='test dw467 '
var[13]='TCO' ; vpos[13]=0
vunits[13]=' (DU)' ; vfactor[13]=1.
vunits_integrated[13]=' DU/yr' ; vfactor_integrated[13]=1.
vscale[13]=y2g ; vlevs[13]=[195+x*15 for x in lin_lev]   #[x*0.5 for x in lin_lev]
vslice[13]=[0]   ; l_integrate_vert[13]=False


###############################################################################

t_filename_label=None
t_title_label=''
if l_timeslice:
    t_title_label=' ('+start_t[0:4]+'-'+end_t[0:4]+')'
    t_filename_label='_'+start_t[0:4]+'_'+end_t[0:4]

# Loop through all selected variables and Read, Process + Plot data
for nn in range(len(select_source)):
    n=select_source[nn]
    print('Reading data from ',sourcedir[n]) 
    try:
        rdata=cf.read(sourcedir[n]+'*.nc')
    except:
        rdata=cf.read(sourcedir[n]+'*.pp')
    # Select variable in the file
    rdata=rdata[vpos[n]]

    # DEAL WITH MULTIPLE VERTICAL LEVELS
    has_Z = rdata.coord('Z', default=None) is not None
    if has_Z and len(rdata.coord('Z').array) > 1:
        # Subspace required levels
        if len(vslice[n]) == 2:
            # Extract required sublevels (number of levels >=2)
            zdata = rdata.subspace(Z=slice(vslice[n][0],vslice[n][1]))
            if l_integrate_vert[n]:
                # Integrate over selected vertical levels
                zdata = zdata.collapse('sum','Z').squeeze()
            else:
                # Mean over selected vertical levels
                zdata = zdata.collapse('mean','Z').squeeze()
        else:
            # Extract selected level (just 1 level)
            zdata = rdata.subspace(Z=vslice[vv[n]]).squeeze()
    else:
        # No need to extract, integrate or mean; proceed with single level
        zdata = rdata

    # DEAL WITH MULTIPLE TIMES
    has_T = zdata.coord('T', default=None) is not None
    if has_T and len(zdata.coord('T').array) > 1:    
	# Subspace required times
        if l_timeslice:
            # If this logical is True select only data between start_t and end_t
            tdata = zdata.subspace(T=cf.wi(cf.dt(start_t), cf.dt(end_t)))
        else:
            # Keep all times in the data set
            tdata = zdata
        # Create seasonal means
        if l_seasonal:
            # Create seasonal indices
            n_years =int(np.size(tdata.dimension_coordinate('T').data)/12)
            djf_i=[0,1]
            mam_i=[]
            jja_i=[]
            son_i=[]
            for t in range(0,n_years):
                djf_i.extend([(t+1)*12-1,(t+1)*12,(t+1)*12+1])
                mam_i.extend([t*12+2,t*12+3,t*12+4])
                jja_i.extend([t*12+5,t*12+6,t*12+7])
                son_i.extend([t*12+8,t*12+9,t*12+10])
                #print(t, djf_i, mam_i, jja_i, son_i)
            djf_i=djf_i[0:-2]
            seas_i=[djf_i,mam_i,jja_i,son_i]

            # Initialise seasonal array
            season=[]
            ndata_s=[]
            pdata_s=[]
            total_s=[]
            # Create seasonal means
            sdata=tdata.array
            # Convert LIS-OTD missing data from 2.e20 to 0.
            if 'LISOTD' in source[n]:
                mask = sdata >= 2.e20
                sdata[mask]=0.

            # Calculate gridbox area in km2
            lat=tdata.coordinate('latitude').array
            lon=tdata.coordinate('longitude').array
            area=area_km2(lat,lon)
            #print(stop)
            for s in range(0,4):
                season.append(sdata[seas_i[s]].mean(axis=0)*vfactor[n]/4.)
                # Convert from flash/km2/yr to flashes/yr
                ndata_s.append(season[s]*area)
                pdata_s.append(ndata_s[s]/np.sum(sdata.mean(axis=0)*vfactor[n]*area)*100.)
                total_s.append(pdata_s[s].sum())
            
        # Multiannual mean using cf collapse
        tdata = tdata.collapse('mean', 'T').squeeze()
    else:
        # No need to select or mean over time; proceed with single time
        tdata = zdata

    # PREPARE FOR PLOTTING
    # Stop interactive display of the figure
    matplotlib.use('Agg')  # Use a non-GUI backend
    # Set Lat and Lon
    lat=tdata.coordinate('latitude').array
    lon=tdata.coordinate('longitude').array
    lon2d, lat2d = np.meshgrid(lon, lat)

    # Extract array and unmask before applying conversion factor 
    data=ma.getdata(tdata.array)
    # Convert LIS-OTD missing data from 2.e20 to 0.
    if 'LISOTD' in source[n]:
        mask = data >= 2.e20
        data[mask]=0.
        
    # Apply conversion factors
    data=data * vfactor[n]
    
    # Calculate global mean or total (including area waiting if required)
    if add_label:
        # The variables below are defined per km2 therefore we need to multiply by surface area to find the total
        if var[n] in ['Strokes','Flashes']:
            # Calculate gridbox area in km2
            area=area_km2(lat,lon)
            # Calculate area weighted data
            ndata = data * area
        else:
            ndata = data
        # Calculate total and mean (over selected_lats) using numpy
        lat_mask = (lat >= selected_lats[0]) & (lat <= selected_lats[1])
        masked_data = ndata[lat_mask, :]
        total = np.sum(masked_data)*vfactor_integrated[n]
        mean = np.mean(masked_data)*vfactor_integrated[n]
        #Calculate relative occurrence as a percentage
        pdata = ndata/np.sum(ndata)*100.

        # Prepare for case when a difference is requested
        if (l_diff or l_ratio) and nn == 0:
            data0 = data
            pdata0 = pdata
            total0 = total
            mean0 = mean
            slabel0 = slabel[n]
        if l_diff and nn == 1:
            data = data0 - data
            pdata = pdata0 - pdata
            vscale[n]=b2r ; vlevs[n]=[x*vlev_factor for x in diff_lev]
            total = total0 - total
            mean = mean0 - mean
            slabel[n] = var[n] + ' difference'+t_title_label+': '+slabel0+ '- '+slabel[n]
        if l_ratio and nn == 1:
            data = np.where(data > log_lev[0], data0 / data, np.nan) 
            pdata = np.where(pdata > exp_lev[0], pdata0 / pdata, np.nan)
            vscale[n]=b2r ; vlevs[n]=ratio_lev
            vscale_norm=b2r ; vlevs_norm=ratio_lev
            #total = total0 / total
            #mean = mean0 / mean
            slabel[n] = slabel0+ '/ '+slabel[n]+'ratio'+t_title_label

        # Create label with integrated value for plotting
        if l_label == 'Total':
            total_label=l_label+' = '+ str(round(total,1))+vunits_integrated[n]
            mean_label=str(round(mean,1))+vunits_integrated[n]
            print(total_label)
        if l_label == 'Mean':
            total_label=str(round(total))+vunits_integrated[n]
            mean_label=l_label+ ' (lat '+str(round(selected_lats[0]))+':'+str(round(selected_lats[1]))+') = '+ str(round(mean))+vunits_integrated[n]
            #mean_label=str(round(mean))+vunits_integrated[n]
            print(mean_label)

    # Stop interactive display of the figure
    matplotlib.use('Agg')  # Use a non-GUI backend

# MULTIANNUAL MEAN PLOTS - Lightning density or standard ratio
###########################################################################################################

    # Define figure and size
    fig = plt.figure(figsize=(8, 11))
    # Define Axes (ax1) and choose aspect ratio and cartopy projection for map
    ax1 = plt.axes(projection=ccrs.EqualEarth(central_longitude=300))
    # Add cartopy features
    # Add coastlines
    ax1.coastlines(resolution='110m')  # coastline resolution options are '110m', '50m', '10m'
    # Define region to plot as [lon1,lon2,lat1,lat2] (default=global plot)
    ax1.set_global()
    # Set title for the plot
    if (l_diff or l_ratio) and nn == 1:
        ax1.set_title(slabel[n], fontsize=15)
        elabel=extra_label[1]
    else:
        ax1.set_title(slabel[n]+var[n] + ' density' + t_title_label, fontsize=15)
        elabel=extra_label[0]

    # Plot gridlines and grid labels (choose color and style of gridlines)
    gl=ax1.gridlines(draw_labels=True,color='grey',linestyle='--')
    gl.top_labels = False
    gl.right_labels = False

    # Set levels and choose color scale
    mylev=vlevs[n]
    #mylev=[0.0,0.01,0.1,1.,10.,20.,50.,60.,70.]
    mycol = matplotlib.colors.ListedColormap(vscale[n])
    # get discrete colormap
    mynorm = matplotlib.colors.BoundaryNorm(mylev, mycol.N, extend='both')

    # Add data
    #ax1.contourf(lon, lat, data, norm=mynorm, cmap=mycol)
    mesh=ax1.pcolormesh(lon2d, lat2d, data, norm=mynorm, cmap=mycol,transform=ccrs.PlateCarree(),
            shading='auto')
    # Add legend at bottom
    if add_label:
        if l_label == 'Mean':
            label=mean_label
        else:
            label=total_label
        if not (l_diff or l_ratio and nn==1):    
            ax1.text(0.65, 0.022, label, transform=ax1.transAxes,
                 backgroundcolor='gainsboro', c='black', fontsize=9.5,
                 horizontalalignment='right', verticalalignment='bottom')    

    if l_extra_label:
        ax1.text(-0.05, 1.05,elabel,transform=ax1.transAxes,ha="left", va="top",fontsize=24)


    # Get position/size of plot and work out position/size of colorbar relative to plot
    pos1 = ax1.get_position()
    pos2 = [pos1.x0 + 0.025, pos1.y0 - 0.04,  pos1.width -0.025*2, 0.015]

    #add colorbar as a separate axes
    ax2 = fig.add_axes(pos2)
    cb2 = matplotlib.colorbar.ColorbarBase(ax2, cmap=mycol,
                            norm=mynorm, orientation='horizontal')

    if not (l_ratio and nn==1):
        cb2.set_label(vunits[n])
    if t_filename_label is not None:
        outfile=outdir+source[n]+'_'+var[n]+t_filename_label+'.png'
        outnorm=outdir+source[n]+'_'+var[n]+t_filename_label+'_norm.png'
        outzonal=outdir+source[n]+'_'+var[n]+t_filename_label+'_zonal.png'
        if l_diff and nn == 1:
            outfile=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'.png'
            outnorm=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'_norm.png'
        if l_ratio and nn == 1:
            outfile=outdir+'Ratio_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'.png'
            outnorm=outdir+'Ratio_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'_norm.png'

    else:
        outfile=outdir+source[n]+'_'+var[n]+'.png'
        outnorm=outdir+source[n]+'_'+var[n]+'_norm.png'
        outzonal=outdir+source[n]+'_'+var[n]+'_zonal.png'
        if l_diff and nn == 1:
            outfile=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'.png'
            outnorm=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'_norm.png'
        if l_ratio and nn == 1:
            outfile=outdir+'Ratio_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'.png'
            outnorm=outdir+'Ratio_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'_norm.png'

    plt.savefig(outfile,dpi=300,bbox_inches='tight')


    # MULTIANNUAL MEAN PLOTS - Lightning occurrence % or normalised ratio
    ##################################################################################################
    # Define figure and size
    fig = plt.figure(figsize=(8, 11))
    # Define Axes (ax1) and choose aspect ratio and cartopy projection for map
    ax1 = plt.axes(projection=ccrs.EqualEarth(central_longitude=300))
    # Add cartopy features
    # Add coastlines
    ax1.coastlines(resolution='110m')  # coastline resolution options are '110m', '50m', '10m'
    # Define region to plot as [lon1,lon2,lat1,lat2] (default=global plot)
    ax1.set_global()
    # Set title for the plot
    if (l_diff or l_ratio) and nn == 1:
        ax1.set_title(slabel[n], fontsize=15)
        elabel=extra_label[3]
    else:
        ax1.set_title(slabel[n]+var[n] + ' normalised' +t_title_label, fontsize=15)
        elabel=extra_label[2]
    # Plot gridlines and grid labels (choose color and style of gridlines)
    gl=ax1.gridlines(draw_labels=True,color='grey',linestyle='--')
    gl.top_labels = False
    gl.right_labels = False

    # Set levels and choose color scale
    mylev=vlevs_norm
    mycol = matplotlib.colors.ListedColormap(vscale_norm)
    # get discrete colormap
    mynorm = matplotlib.colors.BoundaryNorm(mylev, mycol.N, extend='both')

    # Add data
    #ax1.contourf(lon, lat, data, norm=mynorm, cmap=mycol)
    mesh=ax1.pcolormesh(lon2d, lat2d, pdata, norm=mynorm, cmap=mycol,transform=ccrs.PlateCarree(),
            shading='auto')
##    # Add legend at bottom
##    if add_label:
##        if l_label == 'Mean':
##            label=mean_label
##        else:
##            label=total_label
##        if not (l_diff or l_ratio and nn==1):
##            ax1.text(0.65, 0.022, label, transform=ax1.transAxes,
##                 backgroundcolor='gainsboro', c='black', fontsize=9.5,
##                 horizontalalignment='right', verticalalignment='bottom')

    if l_extra_label:
        ax1.text(-0.05, 1.05,elabel,transform=ax1.transAxes,ha="left", va="top",fontsize=24)


    # Get position/size of plot and work out position/size of colorbar relative to plot
    pos1 = ax1.get_position()
    pos2 = [pos1.x0 + 0.025, pos1.y0 - 0.04,  pos1.width -0.025*2, 0.015]

    #add colorbar as a separate axes
    ax2 = fig.add_axes(pos2)
    if (l_diff or l_ratio) and nn == 1:
        cb2 = matplotlib.colorbar.ColorbarBase(ax2, cmap=mycol,
                            norm=mynorm, orientation='horizontal')
    else:
        cb2 = matplotlib.colorbar.ColorbarBase(ax2, cmap=mycol, norm=mynorm,
                            orientation='horizontal',ticks=mylev,
                            format=ticker.FuncFormatter(sci_fmt))

    if not (l_diff or l_ratio and nn==1):
        cb2.set_label('% of total occurrence')
    if t_filename_label is not None:
        outfile=outdir+source[n]+'_'+var[n]+t_filename_label+'.png'
        if l_diff and nn == 1:
            outfile=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'.png'
        if l_ratio and nn == 1:
            outfile=outdir+'Ratio_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'.png'
    else:
        outfile=outdir+source[n]+'_'+var[n]+'.png'
        if l_diff and nn == 1:
            outfile=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'.png'
        if l_ratio and nn == 1:
            outfile=outdir+'Diff_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'.png'

    plt.savefig(outnorm,dpi=300,bbox_inches='tight')


# SEASONAL MEAN PLOTS
###########################################################################################################
    if l_seasonal: 

        # Set levels and choose color scale
        mylev=vlevs_norm
        mycol = matplotlib.colors.ListedColormap(vscale_norm)
        # get discrete colormap
        mynorm = matplotlib.colors.BoundaryNorm(mylev, mycol.N, extend='both')

        # Define figure, axes and size
        fig, axes = plt.subplots(2, 2,figsize=(14,8.5), subplot_kw={'projection': ccrs.EqualEarth(central_longitude=300)})
        axes = axes.flatten()
        # Adjust spacing between plots
        fig.subplots_adjust(bottom=0.15, hspace=0.02)

        # LOOP through seasons
        title_s=[slabel[n][0:-2]+string for string in [': DJF',': MAM',': JJA',': SON']]

        for s in range(len(title_s)):
            print(s)
            ax=axes[s]
            # Define Axes (ax1) and choose aspect ratio and cartopy projection for map
            #ax = plt.axes(projection=ccrs.EqualEarth(central_longitude=300))
            # Define region to plot as [lon1,lon2,lat1,lat2] (default=global plot)
            ax.set_global()
            # Add cartopy features
            # Add coastlines
            ax.coastlines(resolution='110m')  # coastline resolution options are '110m', '50m', '10m'
            # Plot gridlines and grid labels (choose color and style of gridlines)
            gl=ax.gridlines(draw_labels=True,color='grey',linestyle='--')
            gl.top_labels = False
            gl.right_labels = False

            # Add data
            mesh=ax.pcolormesh(lon2d, lat2d, pdata_s[s], norm=mynorm, cmap=mycol,transform=ccrs.PlateCarree(),
                    shading='auto')
            # Add title
            ax.set_title(title_s[s]+' ('+str(round(total_s[s],1))+'%)',fontsize=15)
            # Create label with integrated value for plotting
            if l_label == 'Total':
                total_label='Seasonal = '+ str(round(total_s[s],1))+'%'
            # Add label at bottom
            #if add_label:
            #    ax.text(300,89.9,total_label, backgroundcolor='gainsboro', c='black', fontsize=9.5,
            #            horizontalalignment='center',verticalalignment='bottom')


        # Manually define colour bar position
        # [left, bottom, width, height] in figure coordinates
        cax = fig.add_axes([0.10, 0.12, 0.80, 0.02])
        cb = fig.colorbar(mesh,cax=cax,orientation='horizontal',ticks=mylev,format=ticker.FuncFormatter(sci_fmt))
        cb.ax.tick_params(axis='x', labelsize=12)

        # Add colorbar
        cb = fig.colorbar(mesh, cax=cax, cmap=mycol, norm=mynorm,orientation='horizontal',
                    ticks=mylev,format=ticker.FuncFormatter(sci_fmt))
        cb.set_label('% of total occurrence')

        if t_filename_label is not None:
            outfile=outdir+source[n]+'_SEAS_'+var[n]+t_filename_label+'.png'
            if l_diff and nn == 1:
                outfile=outdir+'Diff_SEAS_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'.png'
        else:
            outfile=outdir+source[n]+'_SEAS_'+var[n]+'.png'
            if l_diff and nn == 1:
                outfile=outdir+'Diff_SEAS_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'.png'

        plt.savefig(outfile,dpi=300,bbox_inches='tight')


