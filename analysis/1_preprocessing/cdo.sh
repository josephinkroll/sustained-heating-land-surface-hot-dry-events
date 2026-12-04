#! /usr/bin/bash

# Paths: $CDH_RAW_DIR (raw products) and $CDH_DATA_DIR (processed data) come from analysis/paths.env.
# Run as a script they are loaded here; when pasting single commands into a shell, run
#   source analysis/load_paths.sh
# first.
[ -n "${BASH_SOURCE[0]:-}" ] && source "$(dirname "${BASH_SOURCE[0]}")/../load_paths.sh"

# cdo must be on the PATH (e.g. activate a conda environment that contains cdo first).
# The file runs top to bottom (bash analysis/1_preprocessing/cdo.sh); the two steps that need outputs of later
# R scripts are commented out and marked below.

# Output folders (cdo does not create them)
mkdir -p $CDH_DATA_DIR/weekly_ts/{t2m_max,t2m_mean,gleam42a_et,gleam42a_H,gleam42a_ef,ssrd,era5_z,era5_precip,stru,net_rad,era5land_sm,era5_et,era5_H,era5_tcc,wind_u,wind_v,somo_sm,fluxcom_H} $CDH_DATA_DIR/dryness_index

# Year ranges: the weekly masters were built from all daily years available per product
# (ERA5 / ERA5-Land 1980-2019, ERA5 radiation 1980-2023, ERA5 precipitation 1980-2022,
# GLEAM v4.2a 1980-2024). All start on 1980-01-01, so week k is the same 7 days in every
# file. Despite the _19802019 names, the analysis reads only the first 2088 weeks
# (1980-2019).

# For max temperature
cdo timselmean,7 -mergetime $CDH_RAW_DIR/t2m/0d25_daily/ERA5_t2m_max/t2m_max.daily.calc.era5.1440_720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/t2m_max/wt2m_max_19802019.nc

#For mean temperature
cdo timselmean,7 -mergetime $CDH_RAW_DIR/t2m/0d25_daily/ERA5_t2m_mean/t2m_mean.daily.calc.era5.1440_720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/t2m_mean/wt2m_mean_19802019.nc

#For Gleam ET
cdo timselmean,7 -mergetime $CDH_RAW_DIR/le_et/et/0d25_daily/Gleam_v4.2/E_{1980..2024}_GLEAM_v4.2a_1440_720.nc $CDH_DATA_DIR/weekly_ts/gleam42a_et/wgleam_et_19802019.nc

#For Gleam H
cdo timselmean,7 -mergetime $CDH_RAW_DIR/sh/0d25_daily/Gleam_v4.2/H_{1980..2024}_GLEAM_v4.2a_1440_720.nc $CDH_DATA_DIR/weekly_ts/gleam42a_H/wgleam_H_19802019.nc

# Gleam H temperature contribution: absolute, for comparison with the absolute advection contribution (which is also unsigned); dates are chosen to match the 2010s decade cut out of other variables 
cdo timselmean,7 -abs -seldate,2009-12-29,2019-12-31 -mergetime $CDH_RAW_DIR/sh/0d25_daily/Gleam_v4.2/H_{2009..2019}_GLEAM_v4.2a_1440_720.nc $CDH_DATA_DIR/weekly_ts/gleam42a_H/sshf_10_abs.nc

#For ssrd
cdo timselmean,7 -mergetime $CDH_RAW_DIR/radiation/ssrd/0d25_daily/ERA5/ssrd.daily.calc.era5.1440_720.{1980..2023}.nc $CDH_DATA_DIR/weekly_ts/ssrd/wssrd_19802019.nc

#For z
cdo timselmean,7 -mergetime $CDH_RAW_DIR/z/0d25_daily/ERA5/z.daily.pl500.era5.1440.720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/era5_z/wz_19802019.nc

#For total precipitation
cdo timselmean,7 -mergetime $CDH_RAW_DIR/pr/0d25_daily/ERA_tp/tp.daily.calc.era5.1440_720.{1980..2022}.nc $CDH_DATA_DIR/weekly_ts/era5_precip/wtp_19802019.nc

#For stru
cdo sub -timselmean,7 -mergetime [ $CDH_RAW_DIR/radiation/str/0d25_daily/era5/str.daily.calc.era5.1440_720.{1980..2023}.nc ] -timselmean,7 -mergetime [ $CDH_RAW_DIR/radiation/strd/0d25_daily/ERA5/strd.daily.calc.era5.1440_720.{1980..2023}.nc ] $CDH_DATA_DIR/weekly_ts/stru/wstru_19802019.nc

#For net radiation
cdo add -timselmean,7 -mergetime [ $CDH_RAW_DIR/radiation/ssr/0d25_daily/ERA5/ssr.daily.calc.era5.1440_720.{1980..2023}.nc ] -timselmean,7 -mergetime [ $CDH_RAW_DIR/radiation/str/0d25_daily/ERA5/str.daily.calc.era5.1440_720.{1980..2023}.nc ] $CDH_DATA_DIR/weekly_ts/net_rad/wnet_rad_19802019.nc

#For total soil moisture ERA5Land
cdo add -add [ -mulc,0.07 [ -timselmean,7 -mergetime $CDH_RAW_DIR/sm/0d25_daily/era5_land.swvl1/swvl1.daily.calc.era5_land.1440_720.{1980..2019}.nc ] -mulc,0.21 [ -timselmean,7 -mergetime $CDH_RAW_DIR/sm/0d25_daily/era5_land.swvl2/swvl2.daily.calc.era5_land.1440_720.{1980..2019}.nc ] ] -mulc,0.72 [ -timselmean,7 -mergetime $CDH_RAW_DIR/sm/0d25_daily/era5_land.swvl3/swvl3.daily.calc.era5_land.1440_720.{1980..2019}.nc ] $CDH_DATA_DIR/weekly_ts/era5land_sm/wsmtot_19802019.nc

#For the freezing mask
cdo gtc,3 -subc,273.15 -shifttime,7d -runmean,3 $CDH_DATA_DIR/weekly_ts/t2m_mean/wt2m_mean_19802019.nc $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask.nc #first two time steps are removed as there is data missing to compute the freezing mask, therefore they are added in the next step, being set to 0 (freezing)
cdo mergetime -mulc,0 -seltimestep,1/2 $CDH_DATA_DIR/weekly_ts/t2m_mean/wt2m_mean_19802019.nc $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask.nc $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled.nc

#For LE from ERA5
cdo timselmean,7 -mergetime $CDH_RAW_DIR/le_et/le/0d25_daily/ERA5_slhf/slhf.daily.fc.era5.1440.720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/era5_et/wgleam_et_19802019.nc

#For H from ERA5
cdo timselmean,7 -mergetime $CDH_RAW_DIR/sh/0d25_daily/ERA5_sshf/sshf.daily.fc.era5.1440.720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/era5_H/wgleam_H_19802019.nc

#For cloud cover from ERA5
cdo timselmean,7 -mergetime $CDH_RAW_DIR/tcc/0d25_daily/ERA5/tcc.daily.an.era5.1440.720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/era5_tcc/w_tcc_19802019.nc

# For wind
cdo timselmean,7 -mergetime $CDH_RAW_DIR/wind/u10/0d25_daily/ERA5/10m_u_daily.calc.era5.1440_720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/wind_u/w10u_19802019.nc
cdo timselmean,7 -mergetime $CDH_RAW_DIR/wind/v10/0d25_daily/ERA5/10m_v_daily.calc.era5.1440_720.{1980..2019}.nc $CDH_DATA_DIR/weekly_ts/wind_v/w10v_19802019.nc

# for evaporative fraction
cdo mulc,28.36 $CDH_DATA_DIR/weekly_ts/gleam42a_et/wgleam_et_19802019.nc $CDH_DATA_DIR/weekly_ts/gleam42a_ef/wgleam_le_19802019.nc

cdo div $CDH_DATA_DIR/weekly_ts/gleam42a_ef/wgleam_le_19802019.nc -add $CDH_DATA_DIR/weekly_ts/gleam42a_ef/wgleam_le_19802019.nc $CDH_DATA_DIR/weekly_ts/gleam42a_H/wgleam_H_19802019.nc $CDH_DATA_DIR/weekly_ts/gleam42a_ef/wgleam_ef_19802019.nc


# Dryness index: mean net radiation / mean precipitation over 1980-2019 (weeks 1..2088; both files continue past 2019)
cdo div -timmean -seltimestep,1/2088 $CDH_DATA_DIR/weekly_ts/net_rad/wnet_rad_19802019.nc -timmean -seltimestep,1/2088 $CDH_DATA_DIR/weekly_ts/era5_precip/wtp_19802019.nc $CDH_DATA_DIR/dryness_index/DI_19802019.nc


#Apply freezing mask to temperature and soil moisture
cdo ifthen $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled.nc $CDH_DATA_DIR/weekly_ts/t2m_max/wt2m_max_19802019.nc $CDH_DATA_DIR/weekly_ts/t2m_max/wt2m_max_19802019_masked.nc
cdo ifthen $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled.nc $CDH_DATA_DIR/weekly_ts/era5land_sm/wsmtot_19802019.nc $CDH_DATA_DIR/weekly_ts/era5land_sm/wsmtot_19802019_masked.nc


# Long-term means 1980-2019 of H, LE and snr over non-frozen weeks only
LT=$CDH_DATA_DIR/plotting_output/regional_stats/ar6_test/ltmean; mkdir -p $LT
FM=$CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled.nc
cdo timmean -ifthen $FM -seltimestep,1/2088 $CDH_DATA_DIR/weekly_ts/gleam42a_H/wgleam_H_19802019.nc $LT/ltmean_H_wk1-2088_nonfrozen.nc
cdo timmean -ifthen $FM -seltimestep,1/2088 $CDH_DATA_DIR/weekly_ts/gleam42a_ef/wgleam_le_19802019.nc $LT/ltmean_LE_wk1-2088_nonfrozen.nc
cdo timmean -ifthen $FM -seltimestep,1/2088 $CDH_DATA_DIR/weekly_ts/net_rad/wnet_rad_19802019.nc $LT/ltmean_netrad_wk1-2088_nonfrozen.nc
cdo timmean $FM $LT/nonfrozen_share_wk1-2088.nc


#Daily advection
mkdir -p $CDH_DATA_DIR/daily_ts/wind_u
mkdir -p $CDH_DATA_DIR/daily_ts/wind_v
mkdir -p $CDH_DATA_DIR/daily_ts/t2m_mean
mkdir -p $CDH_DATA_DIR/daily_ts/advection

cdo seldate,2009-12-29,2019-12-30 -mergetime $CDH_RAW_DIR/wind/u10/0d25_daily/ERA5/10m_u_daily.calc.era5.1440_720.{2009..2019}.nc $CDH_DATA_DIR/daily_ts/wind_u/du10_10_prefix.nc

cdo seldate,2009-12-29,2019-12-30 -mergetime $CDH_RAW_DIR/wind/v10/0d25_daily/ERA5/10m_v_daily.calc.era5.1440_720.{2009..2019}.nc $CDH_DATA_DIR/daily_ts/wind_v/dv10_10_prefix.nc

cdo seldate,2009-12-29,2019-12-30 -mergetime $CDH_RAW_DIR/t2m/0d25_daily/ERA5_t2m_mean/t2m_mean.daily.calc.era5.1440_720.{2009..2019}.nc $CDH_DATA_DIR/daily_ts/t2m_mean/dt2m_mean_10_prefix.nc

# --> then run analysis/4_energy_budget/H_advection_contr_2010s.R (R/terra),
# which reads the three files above and writes daily advection in raw K/s
# (no time-scaling yet) to:
#   $CDH_DATA_DIR/daily_ts/advection/dadv_10_prefix.nc
# and then averages it to weekly itself, i.e. it runs these two steps (shown for reference, not needed here):
# cdo timselmean,7 -abs $CDH_DATA_DIR/daily_ts/advection/dadv_10_prefix.nc $CDH_DATA_DIR/daily_ts/advection/wadv_10_abs_Ks.nc
# cdo mulc,604800 $CDH_DATA_DIR/daily_ts/advection/wadv_10_abs_Ks.nc $CDH_DATA_DIR/daily_ts/advection/wadv_10_abs_Kperweek.nc

#For SoMo.ml
cdo seldate,2009-12-29,2019-12-30 -mergetime $CDH_RAW_DIR/sm/0d25_daily/SoMo.ml_v1_layer1/SoMo.ml_v1_layer1_{2009..2019}.nc $CDH_DATA_DIR/weekly_ts/somo_sm/wsm1_20102019.nc
cdo seldate,2009-12-29,2019-12-30 -mergetime $CDH_RAW_DIR/sm/0d25_daily/SoMo.ml_v1_layer2/SoMo.ml_v1_layer2_{2009..2019}.nc $CDH_DATA_DIR/weekly_ts/somo_sm/wsm2_20102019.nc
cdo seldate,2009-12-29,2019-12-30 -mergetime $CDH_RAW_DIR/sm/0d25_daily/SoMo.ml_v1_layer3/SoMo.ml_v1_layer3_{2009..2019}.nc $CDH_DATA_DIR/weekly_ts/somo_sm/wsm3_20102019.nc

cdo add -add [ -mulc,0.2 [ -timselmean,7 $CDH_DATA_DIR/weekly_ts/somo_sm/wsm1_20102019.nc ] -mulc,0.4 [ -timselmean,7 $CDH_DATA_DIR/weekly_ts/somo_sm/wsm2_20102019.nc ] ] -mulc,0.4 [ -timselmean,7 $CDH_DATA_DIR/weekly_ts/somo_sm/wsm3_20102019.nc ] $CDH_DATA_DIR/weekly_ts/somo_sm/wsmtot_20102019.nc
# Freeze mask for SoMo.ml: needs freeze_mask_filled_10.nc (2010s cut of the freeze mask), which is written by the
# first step of analysis/5_grouped_analyses/weeks_prior_peak/fluxcom_SoMo_events.R. That script then stops because
# wsmtot_20102019_masked.nc is missing: run these two lines, then start fluxcom_SoMo_events.R again.
# cdo setgridtype,lonlat $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled_10.nc $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled_10_fixed.nc
# cdo ifthen $CDH_DATA_DIR/weekly_ts/t2m_mean/freeze_mask_filled_10_fixed.nc $CDH_DATA_DIR/weekly_ts/somo_sm/wsmtot_20102019.nc $CDH_DATA_DIR/weekly_ts/somo_sm/wsmtot_20102019_masked.nc

# For FluxCom H
cdo shifttime,84hour -seldate,2010-01-01,2019-12-27 -mergetime $CDH_RAW_DIR/sh/0d25_8daily/FLUXCOM/H.RS_V006.EBC-ALL.MLM-ALL.METEO-NONE.1440_720.8daily.{2009..2019}.nc $CDH_DATA_DIR/weekly_ts/fluxcom_H/sshf_20102019.nc