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
select_source=[1]
# Select start/end year for analysis
l_timeslice=False ; start_t='2010-1-01' ; end_t='2020-12-31' ; l_seasonal=False
# Select if adding mean or total label (for selected latitudes) at bottom/right of plot
add_label=True; l_label='Total' ; selected_lats=[-90,90] 
# Select to add additional letter label
l_extra_label=True ; extra_label= ['a)','g)','c)','f)']   #['a)','h)','c)','e)']
# Select for difference (0-1)
l_diff = False ; vlev_factor=1
l_ratio= False
############################################################################
############################################################################

source=[None]*20; sourcedir=[None]*20; slabel=[None]*20; var=[None]*20
vunits=[None]*20; vfactor=[None]*20; vunits_integrated=[None]*20; vfactor_integrated=[None]*20
vscale=[None]*20; vlevs=[None]*20; vpos=[None]*20; vslice=[None]*20; l_integrate_vert=[None]*20
vcol=[None]*20; vline=[None]*20

# 1.
source[1]='LISOTDr_N96'
sourcedir[1]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/LISOTD_2025/NetCDF/lisotd_climatology_n96_monthly.nc'
slabel[1]='LIS-OTD '
var[1]='Flashes' ; vpos[1]=0
vunits[1]=r"Flashes $\cdot \, \mathrm{km}^{-2} \cdot \mathrm{yr}^{-1}$" ; vfactor[1]=1.
vunits_integrated[1]=r' billions Flashes $\cdot \, \mathrm{yr}^{-1}$' ; vfactor_integrated[1]=1e-9
vscale[1]=w2b ; vlevs[1]=log_lev
vslice[1]=[0]   ; l_integrate_vert[1]=False
vcol[1]='dimgrey' ; vline[1]='-'

# 2.
source[2]='WGLC_N96'
sourcedir[2]='/gws/ssde/j25b/vision/mrrusso/Observations_monthly/WGLC/N96/wglc_timeseries_n96_monthly.nc'
slabel[2]='WGLC '
var[2]='Strokes' ; vpos[2]=0
vunits[2]=r"Strokes $\cdot \, \mathrm{km}^{-2} \cdot \mathrm{yr}^{-1}$" ; vfactor[2]=365.
vunits_integrated[2]=r' billions Strokes $\cdot \, \mathrm{yr}^{-1}$' ; vfactor_integrated[2]=1e-9
vscale[2]=w2b ; vlevs[2]=log_lev
vslice[2]=[0]   ; l_integrate_vert[2]=False
vcol[2]='black' ; vline[2]='-'

# 3.
source[3]='UKESM1'
sourcedir[3]='/gws/ssde/j25a/ukca/vol2/mrrusso/LiNOx_paper/Data/100LiNOx/Monthly/LiFlashes/ukesm1_flash_timeseries_monthly.nc'
slabel[3]='UKESM1 '
var[3]='Flashes' ; vpos[3]=0
vunits[3]=r"Flashes $\cdot \, \mathrm{km}^{-2} \cdot \mathrm{yr}^{-1}$" ; vfactor[3]=12
vunits_integrated[3]=r' billions Flashes $\cdot \, \mathrm{yr}^{-1}$' ; vfactor_integrated[3]=1e-9
vscale[3]=w2b ; vlevs[3]=log_lev
vslice[3]=[0]   ; l_integrate_vert[3]=False  
vcol[3]="#CC79A7" ; vline[3]='-'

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
    rdata=cf.read(sourcedir[n])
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
            mean_label=l_label+' (lat '+str(round(selected_lats[0]))+':'+str(round(selected_lats[1]))+') = '+ str(round(mean))+vunits_integrated[n]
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
    mycol = matplotlib.colors.ListedColormap(vscale[n])
    # get discrete colormap
    mynorm = matplotlib.colors.BoundaryNorm(mylev, mycol.N, extend='both')

    # Add data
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
        cb2.set_label(r'event $\cdot \, \mathrm{km}^{-2}$ %')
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
            ax=axes[s]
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

        # Manually define colour bar position
        # [left, bottom, width, height] in figure coordinates
        cax = fig.add_axes([0.10, 0.12, 0.80, 0.02])
        cb = fig.colorbar(mesh,cax=cax,orientation='horizontal',ticks=mylev,format=ticker.FuncFormatter(sci_fmt))
        cb.ax.tick_params(axis='x', labelsize=12)

        # Add colorbar
        cb = fig.colorbar(mesh, cax=cax, cmap=mycol, norm=mynorm,orientation='horizontal',
                    ticks=mylev,format=ticker.FuncFormatter(sci_fmt))
        cb.set_label('$\mathrm{km}^{-2}$ %')

        if t_filename_label is not None:
            outfile=outdir+source[n]+'_SEAS_'+var[n]+t_filename_label+'.png'
            if l_diff and nn == 1:
                outfile=outdir+'Diff_SEAS_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+t_filename_label+'.png'
        else:
            outfile=outdir+source[n]+'_SEAS_'+var[n]+'.png'
            if l_diff and nn == 1:
                outfile=outdir+'Diff_SEAS_'+var[n]+'_'+source[select_source[0]]+'_'+source[select_source[1]]+'.png'

        plt.savefig(outfile,dpi=300,bbox_inches='tight')


