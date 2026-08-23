"""Paper-specific WRF loader and renderer for Figs. 12 and 13.

The ten configured cases, section endpoints, 10 km core boxes, 90 km section
length, 0-2 km wind layer, and density-potential-temperature display follow
the manuscript figure definitions.
"""

import os
import re
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import cartopy.crs as ccrs

from netCDF4 import Dataset
from scipy.ndimage import gaussian_filter
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle,ConnectionPatch,Patch
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from matplotlib.gridspec import GridSpecFromSubplotSpec

from wrf import (
	getvar,vertcross,interpline,CoordPair,
	latlon_coords,to_np
)

from cartopy.io.shapereader import Reader
from cartopy.feature import ShapelyFeature
from cartopy.mpl.gridliner import LONGITUDE_FORMATTER,LATITUDE_FORMATTER

try:
	import wrf
	wrf.omp_set_num_threads(8)
except Exception:
	pass

try:
	import cmaps
except Exception:
	cmaps=None


ROOT_DIR=r"<WRF_ROOT>"
SHP_PATH=r"<LOCAL_DATA_ROOT>\china_SHP\省界_Project.shp"
SAVE_DIR=os.path.dirname(os.path.abspath(__file__))
# Use the actual local shapefile name; the original source contained a
# mojibake version of the Chinese filename.
SHP_PATH=os.path.join(r"<LOCAL_DATA_ROOT>\china_SHP", "\u7701\u754c_Project.shp")

CM=1/2.54
FIG_WIDTH_CM=17.6
FIG_WIDTH_IN=FIG_WIDTH_CM*CM
# 17.6 cm double-column width.  Height is kept generous enough for
# 5 rows, but the internal margins below were rebalanced.
CROSS_FIGSIZE=(FIG_WIDTH_IN,22.2*CM)
SCHEMATIC_FIGSIZE=(FIG_WIDTH_IN,23.8*CM)

SAVE_DPI=600
SAVE_PAD_INCHES=0.012
FILL_MAP_AXES=True

# Slightly smaller type avoids collisions after 10 panels are packed into
# one 17.6 cm-wide figure.
FS_TICK=8.0
FS_LABEL=8.0
FS_TITLE=8.0
FS_PANEL=8.0
FS_HEADER=9.0
FS_LEGEND=8.0
FS_CBAR=8.0
FS_SUPTITLE=9.5

plt.rcParams.update({
	"font.size":8,
	"axes.titlesize":FS_TITLE,
	"axes.labelsize":FS_LABEL,
	"xtick.labelsize":FS_TICK,
	"ytick.labelsize":FS_TICK,
	"legend.fontsize":FS_LEGEND,
	"axes.unicode_minus":False,
	"figure.facecolor":"white",
	"savefig.facecolor":"white",
	"font.family":"Arial"
})


def _safe_makedirs_for_file(save_path):
	if save_path is None:
		return
	folder=os.path.dirname(save_path)
	if folder:
		os.makedirs(folder,exist_ok=True)


def find_file(name,root_dir=ROOT_DIR):
	folder_path=os.path.join(root_dir,f"aerosol{name}")
	pattern=re.compile(r"wrfout_d03_2022.*")
	files_and_dirs=os.listdir(folder_path)
	matching_files=[file for file in files_and_dirs if pattern.match(file)]
	matching_files.sort()
	return matching_files


def _haversine_km(lon1,lat1,lon2,lat2):
	R=6371.0
	lon1,lat1,lon2,lat2=map(np.deg2rad,[lon1,lat1,lon2,lat2])
	dlon=lon2-lon1
	dlat=lat2-lat1
	a=np.sin(dlat/2.0)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2.0)**2
	return 2*R*np.arcsin(np.sqrt(a))


def _destination_point(lon_deg,lat_deg,bearing_deg,distance_km):
	"""Return a lon/lat point reached along a great-circle bearing."""
	R=6371.0
	lam1=np.deg2rad(lon_deg)
	phi1=np.deg2rad(lat_deg)
	bearing=np.deg2rad(bearing_deg)
	delta=distance_km/R
	phi2=np.arcsin(
		np.sin(phi1)*np.cos(delta)+
		np.cos(phi1)*np.sin(delta)*np.cos(bearing)
	)
	lam2=lam1+np.arctan2(
		np.sin(bearing)*np.sin(delta)*np.cos(phi1),
		np.cos(delta)-np.sin(phi1)*np.sin(phi2)
	)
	return float(np.rad2deg(lam2)),float(np.rad2deg(phi2))


def _centered_section_endpoints(lon_start,lat_start,lon_end,lat_end,target_length_km):
	"""Preserve the configured midpoint and orientation while standardizing length."""
	if target_length_km is None:
		return lon_start,lat_start,lon_end,lat_end
	center_lon=0.5*(lon_start+lon_end)
	center_lat=0.5*(lat_start+lat_end)
	mean_lat=np.deg2rad(center_lat)
	dx=(lon_end-lon_start)*np.cos(mean_lat)
	dy=lat_end-lat_start
	if np.hypot(dx,dy)==0:
		raise ValueError("剖线端点不能重合。")
	# The configured endpoints define the local rainband orientation and core center.
	bearing_deg=(90.0-np.rad2deg(np.arctan2(dy,dx)))%360.0
	half_length=0.5*float(target_length_km)
	lon_a,lat_a=_destination_point(center_lon,center_lat,bearing_deg+180.0,half_length)
	lon_b,lat_b=_destination_point(center_lon,center_lat,bearing_deg,half_length)
	return lon_a,lat_a,lon_b,lat_b


def _square_box_around_point(lon_c,lat_c,side_km=20.0):
	half_km=side_km/2.0
	dlat=half_km/111.32
	coslat=max(np.cos(np.deg2rad(lat_c)),1.0e-6)
	dlon=half_km/(111.32*coslat)
	return lon_c-dlon,lon_c+dlon,lat_c-dlat,lat_c+dlat


def _line_box_section_range_km(lon1,lat1,lon2,lat2,box_lon_min,box_lon_max,box_lat_min,box_lat_max,n=4001):
	ts=np.linspace(0.0,1.0,n)
	lons_s=lon1+(lon2-lon1)*ts
	lats_s=lat1+(lat2-lat1)*ts
	inside=(
		(lons_s>=box_lon_min)&
		(lons_s<=box_lon_max)&
		(lats_s>=box_lat_min)&
		(lats_s<=box_lat_max)
	)
	if not np.any(inside):
		return None,None
	idx=np.where(inside)[0]
	total_km=_haversine_km(lon1,lat1,lon2,lat2)
	return ts[idx[0]]*total_km,ts[idx[-1]]*total_km


def _fill_bottom_nan(arr,mode="nearest"):
	arr=np.ma.filled(np.ma.array(arr),np.nan).astype(float)
	out=arr.copy()
	nz,nx=out.shape
	for j in range(nx):
		col=out[:,j]
		valid=np.where(np.isfinite(col))[0]
		if valid.size==0:
			out[:,j]=0.0
			continue
		first=valid[0]
		if first>0:
			if mode=="nearest":
				out[:first,j]=out[first,j]
			elif mode=="zero":
				out[:first,j]=0.0
		bad=~np.isfinite(out[:,j])
		if np.any(bad):
			good=np.where(np.isfinite(out[:,j]))[0]
			if good.size>0:
				out[bad,j]=np.interp(np.where(bad)[0],good,out[good,j])
			else:
				out[bad,j]=0.0
	return out


def _safe_contour(ax,X,Z,data,levels,**kwargs):
	data=np.asarray(data)
	finite=np.isfinite(data)
	if not np.any(finite):
		return None
	dmin=np.nanmin(data)
	dmax=np.nanmax(data)
	valid_levels=[lev for lev in levels if dmin<=lev<=dmax]
	if len(valid_levels)==0:
		return None
	return ax.contour(X,Z,data,levels=valid_levels,**kwargs)


def _get_radar_cmap():
	if cmaps is not None:
		try:
			return cmaps.radar_1[7::]
		except Exception:
			pass
	return "turbo"


def _add_map_base(
	ax,
	shp_path=SHP_PATH,
	extent=None,
	grid_step=0.5,
	draw_left_labels=True,
	draw_bottom_labels=True,
	label_size=8,
	linewidth=0.45
):
	if shp_path is not None and os.path.exists(shp_path):
		shape_feature=ShapelyFeature(
			Reader(shp_path).geometries(),
			ccrs.PlateCarree(),
			facecolor="none",
			edgecolor="black",
			linewidth=linewidth
		)
		ax.add_feature(shape_feature)

	if extent is not None:
		ax.set_extent(extent,crs=ccrs.PlateCarree())

	gl=ax.gridlines(
		crs=ccrs.PlateCarree(),
		draw_labels=True,
		linewidth=0.35,
		color="gray",
		alpha=0.34,
		linestyle="--",
		xlocs=mticker.FixedLocator(np.arange(70,140,grid_step)),
		ylocs=mticker.FixedLocator(np.arange(15,55,grid_step)),
		x_inline=False,
		y_inline=False
	)
	gl.top_labels=False
	gl.right_labels=False
	gl.left_labels=draw_left_labels
	gl.bottom_labels=draw_bottom_labels
	gl.xformatter=LONGITUDE_FORMATTER
	gl.yformatter=LATITUDE_FORMATTER
	gl.xlabel_style={"size":label_size,"weight":"normal"}
	gl.ylabel_style={"size":label_size,"weight":"normal"}


def _time_to_string(time_obj):
	try:
		time_dt=pd.to_datetime(to_np(time_obj))
		time_str=time_dt.strftime("%Y-%m-%d_%H:%M:%S")
		if isinstance(time_str,(pd.Index,np.ndarray,list,tuple)):
			return str(time_str[0])
		return str(time_str)
	except Exception:
		return str(to_np(time_obj))


def _short_time_label(time_str):
	s=str(time_str).replace("_"," ")
	if len(s)>19:
		return s[-19:]
	return s


def _case_group(case):
	if "group" in case:
		return str(case["group"])
	label=str(case.get("label",""))
	if "-" in label:
		return label.split("-")[0]
	return label


def _case_period_label(case,fallback=None):
	# Empty strings in CASE_CONFIGS should not suppress the automatic
	# Period 1 / Period 2 column labels.
	val=str(case.get("period_label","")).strip()
	if val:
		return val
	if "period" in case:
		period_names={
			1:"Development stage",
			2:"Late adjustment stage"
		}
		return period_names.get(case["period"],f"Period {case['period']}")
	if fallback is not None:
		return f"Period {fallback}"
	return "Period"


def load_fig14_case(
	i,
	folder_path,
	matching_files,
	lat_start,
	lon_start,
	lat_end,
	lon_end,
	aerosol="AVE",
	label=None,
	shp_path=SHP_PATH,
	xlim=(111,114),
	ylim=(21.5,23),
	height_top_km=12.0,
	dz_m=250,
	env_rain_threshold=1.0,
	focus_main_core=False,
	core_xlim=(25,65),
	smooth_sigma=(1.0,1.0),
	barb_skip_x=5,
	barb_skip_y=3,
	barb_height_km=10.0,
	vertical_w_scale=1.0,
	map_box_km=20.0,
	section_length_km=None,
	wind_layer_bottom_km=0.0,
	wind_layer_top_km=2.0,
	wind_speed_levels=None,
	wind_quiver_skip=3,
	wind_barb_skip=None,
	wind_barb_length=5.6
):
	ncfile_path=os.path.join(folder_path,matching_files[i])
	ncfile=Dataset(ncfile_path)
	if i>0:
		ncfile_prev=Dataset(os.path.join(folder_path,matching_files[i-1]))
	else:
		ncfile_prev=None

	try:
		time=getvar(ncfile,"Times")
		time_str=_time_to_string(time)

		u=getvar(ncfile,"ua")
		v=getvar(ncfile,"va")
		w=getvar(ncfile,"wa")
		z=getvar(ncfile,"z")
		tc=getvar(ncfile,"tc")
		theta=getvar(ncfile,"theta")

		qv=getvar(ncfile,"QVAPOR")
		qc=getvar(ncfile,"QCLOUD")
		qr=getvar(ncfile,"QRAIN")
		qi=getvar(ncfile,"QICE")
		qs=getvar(ncfile,"QSNOW")
		qg=getvar(ncfile,"QGRAUP")

		mdbz=getvar(ncfile,"mdbz")
		ter=getvar(ncfile,"ter")
		lats,lons=latlon_coords(mdbz)

		rain_now=getvar(ncfile,"RAINC")+getvar(ncfile,"RAINNC")
		if ncfile_prev is not None:
			rain_prev=getvar(ncfile_prev,"RAINC")+getvar(ncfile_prev,"RAINNC")
			rain=rain_now-rain_prev
		else:
			rain=rain_now*0.0

		wind_bottom_m=wind_layer_bottom_km*1000.0
		wind_top_m=wind_layer_top_km*1000.0
		z_agl=z-ter
		wind_layer_mask=(z_agl>=wind_bottom_m)&(z_agl<=wind_top_m)
		wind_vertical_dim=u.dims[0]
		u_wind_layer_mean=u.where(wind_layer_mask).mean(dim=wind_vertical_dim,skipna=True)
		v_wind_layer_mean=v.where(wind_layer_mask).mean(dim=wind_vertical_dim,skipna=True)
		windspd_layer_mean=np.sqrt(u_wind_layer_mean**2+v_wind_layer_mean**2)

		qh=qc+qr+qi+qs+qg
		theta_rho=theta*(1.0+0.61*qv-qh)
		env_mask=rain<env_rain_threshold

		try:
			theta_rho_env=theta_rho.where(env_mask).mean(
				dim=("south_north","west_east"),
				skipna=True
			)
			if np.any(np.isnan(to_np(theta_rho_env))):
				theta_rho_env=theta_rho.mean(dim=("south_north","west_east"))
		except Exception:
			theta_rho_env=theta_rho.mean(dim=("south_north","west_east"))

		theta_rho_p=theta_rho-theta_rho_env

		lon_start,lat_start,lon_end,lat_end=_centered_section_endpoints(
			lon_start,lat_start,lon_end,lat_end,section_length_km
		)
		start_point=CoordPair(lat=lat_start,lon=lon_start)
		end_point=CoordPair(lat=lat_end,lon=lon_end)
		cross_levels=np.arange(0,height_top_km*1000+dz_m,dz_m)

		cross_theta=vertcross(theta_rho_p,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)
		cross_u=vertcross(u,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)
		cross_v=vertcross(v,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)
		cross_w=vertcross(w,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)
		cross_tc=vertcross(tc,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)
		cross_qr=vertcross(qr*1000.0,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)
		cross_ice=vertcross((qi+qs+qg)*1000.0,z,wrfin=ncfile,start_point=start_point,end_point=end_point,levels=cross_levels,latlon=True,meta=True)

		try:
			ter_cross=interpline(ter,wrfin=ncfile,start_point=start_point,end_point=end_point)
			ter_cross_km=to_np(ter_cross)/1000.0
		except Exception:
			ter_cross_km=np.zeros(cross_theta.shape[1])

		section_len_km=_haversine_km(lon_start,lat_start,lon_end,lat_end)
		nx=cross_theta.shape[1]
		x_km=np.linspace(0,section_len_km,nx)

		try:
			vertical_coord=to_np(cross_theta.coords["vertical"])
			if np.nanmax(vertical_coord)>100:
				z_km=vertical_coord/1000.0
			else:
				z_km=vertical_coord
		except Exception:
			z_km=np.asarray(cross_levels)/1000.0

		X,Z=np.meshgrid(x_km,z_km)

		mean_lat=0.5*(lat_start+lat_end)
		dx=(lon_end-lon_start)*np.cos(np.deg2rad(mean_lat))
		dy=lat_end-lat_start
		angle=np.arctan2(dy,dx)
		u_tangent=to_np(cross_u)*np.cos(angle)+to_np(cross_v)*np.sin(angle)

		theta_raw=_fill_bottom_nan(to_np(cross_theta),mode="nearest")
		qr_raw=_fill_bottom_nan(to_np(cross_qr),mode="zero")
		ice_raw=_fill_bottom_nan(to_np(cross_ice),mode="zero")
		tc_raw=_fill_bottom_nan(to_np(cross_tc),mode="nearest")
		u_raw=_fill_bottom_nan(u_tangent,mode="nearest")
		w_raw=_fill_bottom_nan(to_np(cross_w),mode="nearest")

		theta_plot=gaussian_filter(theta_raw,sigma=smooth_sigma)
		qr_plot=gaussian_filter(qr_raw,sigma=smooth_sigma)
		ice_plot=gaussian_filter(ice_raw,sigma=smooth_sigma)
		tc_plot=gaussian_filter(tc_raw,sigma=smooth_sigma)
		u_plot=gaussian_filter(u_raw,sigma=smooth_sigma)
		w_plot=gaussian_filter(w_raw,sigma=smooth_sigma)

		lon_mid=0.5*(lon_start+lon_end)
		lat_mid=0.5*(lat_start+lat_end)
		box_lon_min,box_lon_max,box_lat_min,box_lat_max=_square_box_around_point(
			lon_mid,
			lat_mid,
			side_km=map_box_km
		)
		box_x1_km,box_x2_km=_line_box_section_range_km(
			lon_start,
			lat_start,
			lon_end,
			lat_end,
			box_lon_min,
			box_lon_max,
			box_lat_min,
			box_lat_max
		)

		lons_np=to_np(lons)
		lats_np=to_np(lats)
		mdbz_np=to_np(mdbz)
		windspd_np=to_np(windspd_layer_mean)
		u_mean_np=to_np(u_wind_layer_mean)
		v_mean_np=to_np(v_wind_layer_mean)

		focus_mask=(
			(lons_np>=box_lon_min)&
			(lons_np<=box_lon_max)&
			(lats_np>=box_lat_min)&
			(lats_np<=box_lat_max)
		)
		valid_rc=np.where(focus_mask)
		if valid_rc[0].size==0:
			raise ValueError(f"{aerosol} 的 {map_box_km:g}×{map_box_km:g} km focus box 没有和模式网格相交。")

		r0,r1=valid_rc[0].min(),valid_rc[0].max()
		c0,c1=valid_rc[1].min(),valid_rc[1].max()

		lons_sub=lons_np[r0:r1+1,c0:c1+1]
		lats_sub=lats_np[r0:r1+1,c0:c1+1]
		windspd_sub=windspd_np[r0:r1+1,c0:c1+1]
		u_sub=u_mean_np[r0:r1+1,c0:c1+1]
		v_sub=v_mean_np[r0:r1+1,c0:c1+1]

		if wind_speed_levels is None:
			wind_speed_levels=np.arange(0,22.1,2.0)

		if wind_barb_skip is None:
			wind_barb_skip_plot=wind_quiver_skip
		else:
			wind_barb_skip_plot=wind_barb_skip

		return {
			"aerosol":aerosol,
			"label":label if label is not None else aerosol,
			"i":i,
			"time_str":time_str,
			"lat_start":lat_start,
			"lon_start":lon_start,
			"lat_end":lat_end,
			"lon_end":lon_end,
			"lat_mid":lat_mid,
			"lon_mid":lon_mid,
			"xlim":xlim,
			"ylim":ylim,
			"height_top_km":height_top_km,
			"focus_main_core":focus_main_core,
			"core_xlim":core_xlim,
			"barb_skip_x":barb_skip_x,
			"barb_skip_y":barb_skip_y,
			"barb_height_km":barb_height_km,
			"vertical_w_scale":vertical_w_scale,
			"map_box_km":map_box_km,
			"section_length_km":section_length_km,
			"wind_layer_bottom_km":wind_layer_bottom_km,
			"wind_layer_top_km":wind_layer_top_km,
			"wind_speed_levels":wind_speed_levels,
			"wind_barb_skip_plot":max(1,int(wind_barb_skip_plot)),
			"wind_barb_length":wind_barb_length,
			"X":X,
			"Z":Z,
			"x_km":x_km,
			"z_km":z_km,
			"section_len_km":section_len_km,
			"theta_plot":theta_plot,
			"qr_plot":qr_plot,
			"ice_plot":ice_plot,
			"tc_plot":tc_plot,
			"u_plot":u_plot,
			"w_plot":w_plot,
			"ter_cross_km":ter_cross_km,
			"box_lon_min":box_lon_min,
			"box_lon_max":box_lon_max,
			"box_lat_min":box_lat_min,
			"box_lat_max":box_lat_max,
			"box_x1_km":box_x1_km,
			"box_x2_km":box_x2_km,
			"lons_np":lons_np,
			"lats_np":lats_np,
			"mdbz_np":mdbz_np,
			"lons_sub":lons_sub,
			"lats_sub":lats_sub,
			"windspd_sub":windspd_sub,
			"u_sub":u_sub,
			"v_sub":v_sub
		}
	finally:
		ncfile.close()
		if ncfile_prev is not None:
			ncfile_prev.close()


def load_cases(case_configs,root_dir=ROOT_DIR,shp_path=SHP_PATH,**kwargs):
	cases=[]
	for cfg in case_configs:
		aerosol=cfg["aerosol"]
		matching_files=find_file(aerosol,root_dir=root_dir)
		folder_path=os.path.join(root_dir,f"aerosol{aerosol}")
		case=load_fig14_case(
			i=cfg["i"],
			folder_path=folder_path,
			matching_files=matching_files,
			lat_start=cfg["lat_start"],
			lon_start=cfg["lon_start"],
			lat_end=cfg["lat_end"],
			lon_end=cfg["lon_end"],
			aerosol=aerosol,
			label=cfg.get("label",aerosol),
			shp_path=shp_path,
			**kwargs
		)
		for k,v in cfg.items():
			if k not in case:
				case[k]=v
		cases.append(case)
	return cases


def _plot_cross_panel(
	ax,
	case,
	theta_levels=None,
	norm=None,
	show_xlabel=True,
	show_ylabel=True,
	show_yticklabels=True,
	title_prefix=None,
	title_text=None
):
	if theta_levels is None:
		theta_levels=np.arange(-4.0,4.01,0.4)
	if norm is None:
		norm=TwoSlopeNorm(vmin=-4.0,vcenter=0.0,vmax=4.0)

	X=case["X"]
	Z=case["Z"]
	x_km=case["x_km"]
	theta_plot=case["theta_plot"]
	qr_plot=case["qr_plot"]
	ice_plot=case["ice_plot"]
	tc_plot=case["tc_plot"]
	u_plot=case["u_plot"]
	w_plot=case["w_plot"]
	ter_cross_km=case["ter_cross_km"]

	cf=ax.contourf(
		X,
		Z,
		theta_plot,
		levels=theta_levels,
		cmap="RdBu_r",
		norm=norm,
		extend="both",
		zorder=1
	)

	cs_qr=_safe_contour(
		ax,
		X,
		Z,
		qr_plot,
		levels=[0.5,1.5],
		colors="dodgerblue",
		linewidths=0.82,
		linestyles="-",
		zorder=4
	)
	if cs_qr is not None:
		ax.clabel(cs_qr,fmt="%.1f",colors="dodgerblue",fontsize=8.0,inline=True,inline_spacing=2)

	cs_ice=_safe_contour(
		ax,
		X,
		Z,
		ice_plot,
		levels=[0.5,1.0],
		colors="purple",
		linewidths=0.82,
		linestyles="-",
		zorder=5
	)
	if cs_ice is not None:
		ax.clabel(cs_ice,fmt="%.1f",colors="purple",fontsize=8.0,inline=True,inline_spacing=2)

	_safe_contour(
		ax,
		X,
		Z,
		tc_plot,
		levels=[0],
		colors="gray",
		linewidths=0.85,
		linestyles="--",
		zorder=6
	)

	barb_skip_y=case["barb_skip_y"]
	barb_skip_x=case["barb_skip_x"]
	Xb=X[::barb_skip_y,::barb_skip_x]
	Zb=Z[::barb_skip_y,::barb_skip_x]
	Ub=u_plot[::barb_skip_y,::barb_skip_x]
	Wb=w_plot[::barb_skip_y,::barb_skip_x]*case["vertical_w_scale"]
	ter_for_barbs=np.interp(Xb.ravel(),x_km,ter_cross_km).reshape(Xb.shape)
	barb_mask=(Zb>ter_for_barbs+0.05)&(Zb<=case["barb_height_km"])
	Ub=np.where(barb_mask,Ub,np.nan)
	Wb=np.where(barb_mask,Wb,np.nan)

	ax.barbs(
		Xb,
		Zb,
		Ub,
		Wb,
		length=3.0,
		linewidth=0.30,
		color="0.25",
		alpha=0.60,
		pivot="middle",
		barb_increments=dict(half=2,full=4,flag=20),
		sizes=dict(emptybarb=0.035,spacing=0.15,height=0.28),
		zorder=7
	)

	ax.fill_between(x_km,0,ter_cross_km,color="0.78",zorder=20)
	ax.plot(x_km,ter_cross_km,color="0.45",linewidth=0.70,zorder=21)

	if case["focus_main_core"]:
		ax.set_xlim(case["core_xlim"][0],case["core_xlim"][1])
	else:
		ax.set_xlim(0,case["section_len_km"])
	ax.set_ylim(0,case["height_top_km"])

	ax.text(0.012,0.94,"A",transform=ax.transAxes,fontsize=FS_PANEL,fontweight="bold",va="top",ha="left")
	ax.text(0.985,0.94,"A′",transform=ax.transAxes,fontsize=FS_PANEL,fontweight="bold",va="top",ha="right")

	if show_xlabel:
		ax.set_xlabel("Distance (km)",fontsize=FS_LABEL,labelpad=1.2)
	else:
		ax.set_xlabel("")
		ax.tick_params(labelbottom=False)

	if show_ylabel:
		ax.set_ylabel("Height (km)",fontsize=FS_LABEL,labelpad=1.2)
	else:
		ax.set_ylabel("")
	if not show_yticklabels:
		ax.tick_params(labelleft=False)

	ax.tick_params(labelsize=FS_TICK,width=0.60,length=2.2,pad=1.2)

	if title_text is None:
		if title_prefix is None:
			title_text=f"{case['label']}  {_short_time_label(case['time_str'])}"
		elif str(title_prefix).strip():
			title_text=f"{title_prefix}  {_short_time_label(case['time_str'])}"
		else:
			title_text=_short_time_label(case["time_str"])
	ax.text(
		0.50,
		0.985,
		title_text,
		transform=ax.transAxes,
		ha="center",
		va="top",
		fontsize=FS_TITLE,
		fontweight="bold",
		bbox=dict(facecolor="white",edgecolor="none",alpha=0.82,pad=0.28),
		zorder=35
	)

	if (case["box_x1_km"] is not None) and (case["box_x2_km"] is not None):
		trans_xaxis=blended_transform_factory(ax.transData,ax.transAxes)
		ax.plot(
			[case["box_x1_km"],case["box_x1_km"]],
			[0.0,0.035],
			transform=trans_xaxis,
			color="black",
			linewidth=0.9,
			solid_capstyle="butt",
			zorder=30,
			clip_on=False
		)
		ax.plot(
			[case["box_x2_km"],case["box_x2_km"]],
			[0.0,0.035],
			transform=trans_xaxis,
			color="black",
			linewidth=0.9,
			solid_capstyle="butt",
			zorder=30,
			clip_on=False
		)

	for spine in ax.spines.values():
		spine.set_linewidth(0.60)

	return cf

def _plot_mdbz_location_panel(
	ax,
	case,
	shp_path=SHP_PATH,
	show_bottom_labels=True,
	show_left_labels=True,
	title=None
):
	radar_cmap=_get_radar_cmap()
	_add_map_base(
		ax,
		shp_path=shp_path,
		extent=[case["xlim"][0],case["xlim"][1],case["ylim"][0],case["ylim"][1]],
		grid_step=0.5,
		draw_left_labels=show_left_labels,
		draw_bottom_labels=show_bottom_labels,
		label_size=FS_TICK,
		linewidth=0.38
	)

	cf=ax.contourf(
		case["lons_np"],
		case["lats_np"],
		case["mdbz_np"],
		cmap=radar_cmap,
		levels=np.arange(0,71,5),
		extend="both",
		transform=ccrs.PlateCarree(),
		zorder=1
	)

	ax.plot(
		[case["lon_start"],case["lon_end"]],
		[case["lat_start"],case["lat_end"]],
		color="black",
		linewidth=0.90,
		transform=ccrs.PlateCarree(),
		zorder=5
	)
	ax.scatter(
		[case["lon_start"],case["lon_end"]],
		[case["lat_start"],case["lat_end"]],
		color="black",
		s=7,
		transform=ccrs.PlateCarree(),
		zorder=6
	)
	ax.text(
		case["lon_start"],
		case["lat_start"],
		" A",
		fontsize=8,
		fontweight="bold",
		transform=ccrs.PlateCarree(),
		zorder=7
	)
	ax.text(
		case["lon_end"],
		case["lat_end"],
		" A′",
		fontsize=8,
		fontweight="bold",
		transform=ccrs.PlateCarree(),
		zorder=7
	)

	rect=Rectangle(
		(case["box_lon_min"],case["box_lat_min"]),
		case["box_lon_max"]-case["box_lon_min"],
		case["box_lat_max"]-case["box_lat_min"],
		fill=False,
		edgecolor="black",
		linewidth=1.0,
		linestyle="-",
		transform=ccrs.PlateCarree(),
		zorder=9
	)
	ax.add_patch(rect)

	if title is None:
		title="Reflectivity & section"
	ax.set_title(title,fontsize=FS_TITLE,fontweight="bold",pad=1.5)

	if FILL_MAP_AXES:
		ax.set_aspect("auto")

	for spine in ax.spines.values():
		spine.set_linewidth(0.6)

	return cf


def _plot_wind_focus_panel(
	ax,
	case,
	shp_path=SHP_PATH,
	show_bottom_labels=False,
	show_left_labels=False,
	title=None
):
	extent=[
		case["box_lon_min"],
		case["box_lon_max"],
		case["box_lat_min"],
		case["box_lat_max"]
	]
	_add_map_base(
		ax,
		shp_path=shp_path,
		extent=extent,
		grid_step=0.10,
		draw_left_labels=show_left_labels,
		draw_bottom_labels=show_bottom_labels,
		label_size=FS_TICK,
		linewidth=0.32
	)

	cf=ax.contourf(
		case["lons_sub"],
		case["lats_sub"],
		case["windspd_sub"],
		cmap="viridis",
		levels=case["wind_speed_levels"],
		extend="both",
		transform=ccrs.PlateCarree(),
		zorder=1
	)

	ax.set_extent(
		[
			np.nanmin(case["lons_sub"]),
			np.nanmax(case["lons_sub"]),
			np.nanmin(case["lats_sub"]),
			np.nanmax(case["lats_sub"])
		],
		crs=ccrs.PlateCarree()
	)

	b_skip=case["wind_barb_skip_plot"]
	ax.barbs(
		case["lons_sub"][::b_skip,::b_skip],
		case["lats_sub"][::b_skip,::b_skip],
		case["u_sub"][::b_skip,::b_skip],
		case["v_sub"][::b_skip,::b_skip],
		transform=ccrs.PlateCarree(),
		length=case["wind_barb_length"]*0.52,
		linewidth=0.30,
		color="black",
		alpha=0.82,
		pivot="middle",
		barb_increments=dict(half=2,full=4,flag=20),
		sizes=dict(emptybarb=0.04,spacing=0.14,height=0.28),
		zorder=7,
		clip_on=True
	)

	ax.plot(
		[case["lon_start"],case["lon_end"]],
		[case["lat_start"],case["lat_end"]],
		color="black",
		linewidth=0.85,
		transform=ccrs.PlateCarree(),
		zorder=8,
		clip_on=True
	)
	ax.scatter(
		[case["lon_mid"]],
		[case["lat_mid"]],
		color="black",
		s=10,
		marker="x",
		transform=ccrs.PlateCarree(),
		zorder=9,
		clip_on=True
	)

	if title is None:
		title=f"{case['map_box_km']:g}×{case['map_box_km']:g} km wind"
	ax.set_title(title,fontsize=FS_TITLE,fontweight="bold",pad=1.5)

	if FILL_MAP_AXES:
		ax.set_aspect("auto")

	for spine in ax.spines.values():
		spine.set_linewidth(0.6)

	return cf


def _add_zoom_connections(fig,ax_left,ax_right,case,lw=0.90,color="#d62728",alpha=0.88):
	pairs=[
		((case["box_lon_max"],case["box_lat_max"]),(0.0,1.0)),
		((case["box_lon_max"],case["box_lat_min"]),(0.0,0.0))
	]
	for xyA,xyB in pairs:
		con=ConnectionPatch(
			xyA=xyA,
			xyB=xyB,
			coordsA=ax_left.transData,
			coordsB=ax_right.transAxes,
			axesA=ax_left,
			axesB=ax_right,
			color=color,
			linewidth=lw,
			alpha=alpha,
			zorder=40,
			clip_on=False
		)
		fig.add_artist(con)

def _group_labels_from_cases(cases,nrows=5,ncols=2):
	labels=[]
	for r in range(nrows):
		k=r*ncols
		if k<len(cases):
			labels.append(_case_group(cases[k]))
		else:
			labels.append("")
	return labels


def _period_labels_from_cases(cases,ncols=2):
	labels=[]
	for c in range(ncols):
		if c<len(cases):
			labels.append(_case_period_label(cases[c],fallback=c+1))
		else:
			labels.append(f"Period {c+1}")
	return labels


def _panel_label(index):
	"""Return journal-style sequential panel labels (a), (b), ..."""
	letters=[]
	n=int(index)
	while True:
		letters.append(chr(97+n%26))
		n=n//26-1
		if n<0:
			break
	return "("+"".join(reversed(letters))+")"


def _add_top_column_titles(fig,top_axes,labels,ypad=0.006):
	for ax,label in zip(top_axes,labels):
		pos=ax.get_position()
		fig.text(
			(pos.x0+pos.x1)/2,
			pos.y1+ypad,
			label,
			ha="center",
			va="bottom",
			fontsize=FS_HEADER,
			fontweight="bold"
		)


def _add_left_row_titles(fig,left_axes,labels,x=0.020):
	for ax,label in zip(left_axes,labels):
		pos=ax.get_position()
		fig.text(
			x,
			(pos.y0+pos.y1)/2,
			label,
			ha="center",
			va="center",
			rotation=90,
			fontsize=FS_HEADER,
			fontweight="bold"
		)


def _add_nested_period_titles(fig,cell_axes,labels,ypad=0.004):
	nrows=len(cell_axes)
	ncols=len(cell_axes[0])
	for c in range(ncols):
		pair=None
		for r in range(nrows):
			if cell_axes[r][c] is not None:
				pair=cell_axes[r][c]
				break
		if pair is None:
			continue
		p1=pair[0].get_position()
		p2=pair[1].get_position()
		fig.text(
			(p1.x0+p2.x1)/2,
			max(p1.y1,p2.y1)+ypad,
			labels[c],
			ha="center",
			va="bottom",
			fontsize=FS_HEADER,
			fontweight="bold"
		)


def _add_nested_row_titles(fig,cell_axes,labels,x=0.012):
	nrows=len(cell_axes)
	ncols=len(cell_axes[0])
	for r in range(nrows):
		pair=None
		for c in range(ncols):
			if cell_axes[r][c] is not None:
				pair=cell_axes[r][c]
				break
		if pair is None:
			continue
		p1=pair[0].get_position()
		p2=pair[1].get_position()
		fig.text(
			x,
			(min(p1.y0,p2.y0)+max(p1.y1,p2.y1))/2,
			labels[r],
			ha="center",
			va="center",
			rotation=90,
			fontsize=FS_HEADER,
			fontweight="bold"
		)


def _add_map_pair_headers(fig,cell_axes,left_label="Reflectivity & section",right_label="20×20 km wind",ypad=0.0015):
	"""Identify the two map types without competing with the period headers."""
	if not cell_axes or not cell_axes[0]:
		return
	for c,pair in enumerate(cell_axes[0]):
		if pair is None:
			continue
		pair[0].text(
			0.50,0.985,left_label,
			transform=pair[0].transAxes,
			ha="center",va="top",fontsize=7.0,fontweight="bold",
			bbox=dict(facecolor="white",edgecolor="none",alpha=0.72,pad=0.16),zorder=52
		)
		pair[1].text(
			0.50,0.985,right_label,
			transform=pair[1].transAxes,
			ha="center",va="top",fontsize=7.0,fontweight="bold",
			bbox=dict(facecolor="white",edgecolor="none",alpha=0.72,pad=0.16),zorder=52
		)


def plot_cross_sections_5groups_2periods(
	cases,
	save_path=None,
	show=True,
	fig_dpi=SAVE_DPI,
	suptitle=None
):
	nrows=5
	ncols=2
	if len(cases)==0:
		raise ValueError("cases 为空。")
	if len(cases)<nrows*ncols:
		print(f"注意：当前 cases 数量为 {len(cases)}，不足 10 个，空白位置会自动隐藏。")

	fig=plt.figure(figsize=CROSS_FIGSIZE)
	top=0.952 if suptitle is None else 0.922
	gs=fig.add_gridspec(
		nrows,
		ncols,
		left=0.120,
		right=0.985,
		top=top,
		bottom=0.155,
		hspace=0.315,
		wspace=0.095
	)

	theta_levels=np.arange(-4.0,4.01,0.4)
	theta_norm=TwoSlopeNorm(vmin=-4.0,vcenter=0.0,vmax=4.0)

	cf_cross=None
	top_axes=[]
	left_axes=[]

	for r in range(nrows):
		for c in range(ncols):
			k=r*ncols+c
			ax=fig.add_subplot(gs[r,c])
			if r==0:
				top_axes.append(ax)
			if c==0:
				left_axes.append(ax)

			if k>=len(cases):
				ax.axis("off")
				continue

			case=cases[k]
			# Row labels already show MIN/025/AVE/075/MAX and column labels show
			# Period 1/Period 2, so the panel title only needs the valid time.
			cf_cross=_plot_cross_panel(
				ax,
				case,
				theta_levels=theta_levels,
				norm=theta_norm,
				show_xlabel=(r==nrows-1),
				show_ylabel=False,
				show_yticklabels=(c==0),
				title_text=_short_time_label(case["time_str"])
			)

	row_labels=_group_labels_from_cases(cases,nrows=nrows,ncols=ncols)
	col_labels=_period_labels_from_cases(cases,ncols=ncols)
	_add_top_column_titles(fig,top_axes,col_labels,ypad=0.004)
	_add_left_row_titles(fig,left_axes,row_labels,x=0.022)
	fig.text(0.070,0.55,"Height (km)",ha="center",va="center",rotation=90,fontsize=FS_LABEL)

	legend_lines=[
		Line2D([0],[0],color="dodgerblue",lw=1.0),
		Line2D([0],[0],color="purple",lw=1.0),
		Line2D([0],[0],color="gray",lw=1.0,ls="--"),
		Line2D([0],[0],color="0.45",lw=0.8)
	]
	legend_labels=[
		r"$q_r$",
		r"$q_i+q_s+q_g$",
		"0°C",
		"Terrain"
	]
	fig.legend(
		legend_lines,
		legend_labels,
		loc="lower center",
		bbox_to_anchor=(0.5,0.091),
		ncol=4,
		fontsize=FS_LEGEND,
		frameon=True,
		framealpha=1,
		borderpad=0.26,
		handlelength=1.6,
		columnspacing=0.9
	)

	if cf_cross is not None:
		cax=fig.add_axes([0.220,0.056,0.560,0.0135])
		cbar=fig.colorbar(cf_cross,cax=cax,orientation="horizontal")
		cbar.set_label(r"$\theta_\rho'$ (K)",fontsize=FS_CBAR,labelpad=1.2)
		cbar.ax.tick_params(labelsize=FS_TICK,length=1.8,pad=1.1)

	if suptitle is not None:
		fig.suptitle(suptitle,fontsize=FS_SUPTITLE,fontweight="bold",y=0.988)

	if save_path is not None:
		_safe_makedirs_for_file(save_path)
		# Do not use bbox_inches='tight' here; fixed figure coordinates are more
		# predictable for journal-width multi-panel figures and avoid label shifts.
		fig.savefig(save_path,dpi=fig_dpi,pad_inches=SAVE_PAD_INCHES)

	if show:
		plt.show()
	else:
		plt.close(fig)

	return fig

def plot_location_maps_5groups_2periods_with_wind(
	cases,
	shp_path=SHP_PATH,
	save_path=None,
	show=True,
	fig_dpi=SAVE_DPI,
	suptitle=None
):
	nrows=5
	ncols=2
	if len(cases)==0:
		raise ValueError("cases 为空。")
	if len(cases)<nrows*ncols:
		print(f"注意：当前 cases 数量为 {len(cases)}，不足 10 个，空白位置会自动隐藏。")

	fig=plt.figure(figsize=SCHEMATIC_FIGSIZE)
	top=0.952 if suptitle is None else 0.922
	gs=fig.add_gridspec(
		nrows,
		ncols,
		left=0.090,
		right=0.985,
		top=top,
		bottom=0.150,
		hspace=0.130,
		wspace=0.040
	)

	cf_dbz=None
	cf_wind=None
	cell_axes=[[None for _ in range(ncols)] for _ in range(nrows)]

	for r in range(nrows):
		for c in range(ncols):
			k=r*ncols+c

			if k>=len(cases):
				ax_blank=fig.add_subplot(gs[r,c])
				ax_blank.axis("off")
				continue

			case=cases[k]
			sub=GridSpecFromSubplotSpec(
				1,
				2,
				subplot_spec=gs[r,c],
				width_ratios=[1.48,1.00],
				wspace=0.040
			)

			ax_mdbz=fig.add_subplot(sub[0,0],projection=ccrs.PlateCarree())
			ax_wind=fig.add_subplot(sub[0,1],projection=ccrs.PlateCarree())
			cell_axes[r][c]=(ax_mdbz,ax_wind)

			time_label=_short_time_label(case["time_str"])

			cf_dbz=_plot_mdbz_location_panel(
				ax_mdbz,
				case,
				shp_path=shp_path,
				show_bottom_labels=(r==nrows-1),
				show_left_labels=(c==0),
				title=""
			)

			cf_wind=_plot_wind_focus_panel(
				ax_wind,
				case,
				shp_path=shp_path,
				show_bottom_labels=False,
				show_left_labels=False,
				title=""
			)

			_add_zoom_connections(fig,ax_mdbz,ax_wind,case)

			# Put time in a small semi-transparent tag.  It is kept inside the map
			# panel so it does not compete with column/row headers.
			ax_mdbz.text(
				0.015,
				0.025,
				time_label,
				transform=ax_mdbz.transAxes,
				fontsize=8.0,
				fontweight="normal",
				ha="left",
				va="bottom",
				bbox=dict(facecolor="white",edgecolor="none",alpha=0.68,pad=0.25),
				zorder=50
			)
			ax_mdbz.text(
				0.015,
				0.965,
				_panel_label(k),
				transform=ax_mdbz.transAxes,
				fontsize=FS_PANEL,
				fontweight="bold",
				color="black",
				ha="left",
				va="top",
				bbox=dict(facecolor="white",edgecolor="none",alpha=0.72,pad=0.18),
				zorder=51
			)

			# Only the first row needs a visible zoom tag; repeated tags in all rows
			# waste space in the already small wind panels.
			if r==0:
				ax_wind.text(
					0.015,
					0.025,
					"zoom",
					transform=ax_wind.transAxes,
					fontsize=8.0,
					fontweight="normal",
					ha="left",
					va="bottom",
					bbox=dict(facecolor="white",edgecolor="none",alpha=0.68,pad=0.25),
					zorder=50
				)

	row_labels=_group_labels_from_cases(cases,nrows=nrows,ncols=ncols)
	col_labels=_period_labels_from_cases(cases,ncols=ncols)
	_add_nested_period_titles(fig,cell_axes,col_labels,ypad=0.004)
	_add_map_pair_headers(fig,cell_axes,left_label="Composite reflectivity",right_label="0-2 km wind")
	_add_nested_row_titles(fig,cell_axes,row_labels,x=0.022)

	legend_handles=[
		Line2D([0],[0],color="black",lw=0.90),
		Patch(facecolor="none",edgecolor="black",linewidth=1.0),
		Line2D([0],[0],color="#d62728",lw=0.90,alpha=0.88),
		Line2D([0],[0],marker="o",color="black",lw=0,markersize=3.2),
		Line2D([0],[0],marker="x",color="black",lw=0,markersize=4.0)
	]
	legend_labels=[
		"90 km A–A′ section",
		"10×10 km core box",
		"zoom guide",
		"endpoints",
		"box center"
	]
	fig.legend(
		legend_handles,
		legend_labels,
		loc="lower center",
		bbox_to_anchor=(0.5,0.093),
		ncol=5,
		fontsize=FS_LEGEND,
		frameon=True,
		framealpha=1,
		borderpad=0.25,
		handlelength=1.4,
		columnspacing=0.65
	)

	if cf_dbz is not None:
		cax1=fig.add_axes([0.145,0.052,0.320,0.013])
		cbar1=fig.colorbar(cf_dbz,cax=cax1,orientation="horizontal")
		cbar1.set_label("Composite reflectivity (dBZ)",fontsize=FS_CBAR,labelpad=1.0)
		cbar1.ax.tick_params(labelsize=FS_TICK,length=1.6,pad=1.0)

	if cf_wind is not None:
		cax2=fig.add_axes([0.560,0.052,0.320,0.013])
		cbar2=fig.colorbar(cf_wind,cax=cax2,orientation="horizontal")
		cbar2.set_label(
			f"{cases[0]['wind_layer_bottom_km']:g}–{cases[0]['wind_layer_top_km']:g} km AGL wind speed (m s$^{{-1}}$)",
			fontsize=FS_CBAR,
			labelpad=1.0
		)
		cbar2.ax.tick_params(labelsize=FS_TICK,length=1.6,pad=1.0)

	if suptitle is not None:
		fig.suptitle(suptitle,fontsize=FS_SUPTITLE,fontweight="bold",y=0.988)

	if save_path is not None:
		_safe_makedirs_for_file(save_path)
		fig.savefig(save_path,dpi=fig_dpi,pad_inches=SAVE_PAD_INCHES)

	if show:
		plt.show()
	else:
		plt.close(fig)

	return fig

# Each configured line is centered on the Fig. 8 10×10 km maximum-PSD core;
# its endpoint direction follows the local main rainband.  The v3 loader
# retains those centers and directions, then regenerates every section at 90 km.
CASE_CONFIGS_5X2=[
	{
		"group":"MIN",
		"period":1,
		"period_label":"",
		"label":"MIN-1",
		"aerosol":"MIN",
		"i":115,
		"lat_start":21.6,
		"lon_start":112.4,
		"lat_end":22.2,
		"lon_end":113.0
	},
	{
		"group":"MIN",
		"period":2,
		"period_label":"",
		"label":"MIN-2",
		"aerosol":"MIN",
		"i":125,
		"lat_start":21.7,
		"lon_start":112.8,
		"lat_end":22.0,
		"lon_end":113.6
	},
	{
		"group":"025",
		"period":1,
		"period_label":"",
		"label":"025-1",
		"aerosol":"025",
		"i":115,
		"lat_start":21.9,
		"lon_start":112.5,
		"lat_end":22.1,
		"lon_end":113.0
	},
	{
		"group":"025",
		"period":2,
		"period_label":"",
		"label":"025-2",
		"aerosol":"025",
		"i":125,
		"lat_start":21.9,
		"lon_start":112.8,
		"lat_end":22.2,
		"lon_end":113.6
	},
	{
		"group":"AVE",
		"period":1,
		"period_label":"",
		"label":"AVE-1",
		"aerosol":"AVE",
		"i":115,
		"lat_start":22.1,
		"lon_start":113.0,
		"lat_end":22.3,
		"lon_end":113.6
	},
	{
		"group":"AVE",
		"period":2,
		"period_label":"",
		"label":"AVE-2",
		"aerosol":"AVE",
		"i":125,
		"lat_start":21.8,
		"lon_start":113.0,
		"lat_end":22.2,
		"lon_end":113.6
	},
	{
		"group":"075",
		"period":1,
		"period_label":"",
		"label":"075-1",
		"aerosol":"075",
		"i":118,
		"lat_start":21.8,
		"lon_start":112.6,
		"lat_end":22.1,
		"lon_end":113.2
	},
	{
		"group":"075",
		"period":2,
		"period_label":"Period 2",
		"label":"075-2",
		"aerosol":"075",
		"i":125,
		"lat_start":21.8,
		"lon_start":113.0,
		"lat_end":22.2,
		"lon_end":113.6
	},
	{
		"group":"MAX",
		"period":1,
		"period_label":"",
		"label":"MAX-1",
		"aerosol":"MAX",
		"i":115,
		"lat_start":21.72,
		"lon_start":112.8,
		"lat_end":22.32,
		"lon_end":113.4
	},
	{
		"group":"MAX",
		"period":2,
		"period_label":"",
		"label":"MAX-2",
		"aerosol":"MAX",
		"i":125,
		"lat_start":21.8,
		"lon_start":113.0,
		"lat_end":22.2,
		"lon_end":113.6
	}
]


if __name__=="__main__":
	cases_5x2=load_cases(
		CASE_CONFIGS_5X2,
		root_dir=ROOT_DIR,
		shp_path=SHP_PATH,
		xlim=(111,114),
		ylim=(21.5,23),
		height_top_km=12.0,
		dz_m=250,
		env_rain_threshold=1.0,
		focus_main_core=False,
		vertical_w_scale=1.0,
		barb_skip_x=5,
		barb_skip_y=3,
		map_box_km=10.0,
		section_length_km=90.0,
		wind_layer_bottom_km=0.0,
		wind_layer_top_km=2.0,
		wind_quiver_skip=3,
		wind_barb_length=5.6
	)

	plot_cross_sections_5groups_2periods(
		cases_5x2,
		save_path=os.path.join(SAVE_DIR,"Fig14_cross_sections_5x2_90km_v3.png"),
		show=False,
		fig_dpi=SAVE_DPI,
		suptitle=None
	)

	plot_location_maps_5groups_2periods_with_wind(
		cases_5x2,
		shp_path=SHP_PATH,
		save_path=os.path.join(SAVE_DIR,"Fig14_location_maps_with_zoom_wind_5x2_90km_v3.png"),
		show=False,
		fig_dpi=SAVE_DPI,
		suptitle=None
	)
