# regions.R
#
# Region configuration.  Everything that differs between regions lives here,
# so adding a region (with yearly NetCDF precipitation files) means adding an
# entry to `regions`, and adding an input dataset for a region means adding
# an entry to its `datasets`.
#
# Each region has settings about the place (map borders, shapefile, gold
# standards, colour limits, Shiny defaults), shared by all its datasets, and
# one or more input datasets (where the yearly precipitation files are and
# how to read them).  get_region(region, dataset) combines the two.
#
# Region and dataset names (the list names) must be lower-case letters and
# digits only: they are joined with "_" in run names, e.g.
# ethiopia_imerg_2001-2024_doy1-240_onset.
#
# Relative paths are resolved against the root (base) directory, e.g.
# "data/..." is <base_dir>/data/....
#
# Region fields:
#   label            display name of the place
#   default_dataset  dataset used when none is given (e.g. no --dataset)
#   datasets         named list of input datasets.  Each:
#     label          display name, e.g. "IMERG 0.25°"
#     data_dir       folder with one NetCDF file per year
#     data_name      name of the data set, used in the message telling users
#                    to download it when the files are missing
#     file_fmt       sprintf format giving a year's file name
#     var_name       precipitation variable in the NetCDF files
#     dim_names      names of the lon, lat and time dimensions in the files
#                    (the first time step must be January 1)
#   map_regions    country outlines drawn on maps (maps::map("world", ...))
#   shapefile      optional polygon overlay drawn on maps (NULL = none)
#   gold_standard  NULL, or a named list of gold standard datasets (used for
#                  runs of every input dataset of the region; they must be on
#                  the same grid).  Each:
#                    file       NetCDF file holding all years
#                    var_name   variable name
#                    dim_names  c(lon = , lat = , year = ) dimension names
#                    direction  "onset" or "retreat": used only for runs with
#                               this direction
#                    origin     "MM-DD": the date that a value of 1 refers to;
#                               day of year is computed per year, so Feb 29
#                               is handled correctly
#                    label      display name
#                    overlay    TRUE for the dataset shown by default as a
#                               vertical line in the Shiny time series (the
#                               user can switch to any other dataset)
#   zlim           optional colour-limit overrides for maps.  Each override is
#                  list(<map name> = list(mean = c(lo, hi), sd = c(lo, hi)));
#                  give only the panels you want to change (NULL = automatic).
#                  Overrides can apply to every window of a direction, or to
#                  one window only:
#                    zlim = list(
#                      onset   = list(dev_expl = list(mean = c(0, 1))),
#                      retreat = list(),
#                      windows = list(
#                        "onset_doy150-365" = list(chpt = list(mean = c(150, 300)))
#                      ))
#                  Window keys are "<direction>_doy<start>-<end>", the end of
#                  the run tag.  Precedence: built-in default < direction <
#                  window.  The built-in default for chpt (and the gold
#                  standard maps) is the run's own window, so chpt rarely
#                  needs an override.
#   shiny          defaults for the Shiny app

india_map_regions <- c("India", "Pakistan", "China", "Nepal",
                       "Bhutan", "Bangladesh", "Myanmar", "Sri Lanka")

ethiopia_map_regions <- c("Ethiopia", "Eritrea", "Djibouti", "Somalia",
                          "Somaliland", "Kenya", "South Sudan", "Sudan")

regions <- list(

  india = list(
    label           = "India",
    default_dataset = "imd",
    datasets = list(
      imd = list(
        label     = "IMD 0.25\u00b0",
        data_dir  = "data/india_onset/IMD_25by25",
        data_name = "IMD25x25",
        file_fmt  = "data_%d.nc",
        var_name  = "RAINFALL",
        dim_names = c(lon = "LONGITUDE", lat = "LATITUDE", time = "TIME")
      )
    ),
    map_regions = india_map_regions,
    shapefile   = NULL,
    gold_standard = list(
      o2_any = list(
        file      = "data/india_onset/O2_onset_full_timeseries_025x025_withoutMOK.nc4",
        var_name  = "O2_onset",
        dim_names = c(lon = "lon", lat = "lat", year = "year"),
        direction = "onset",
        origin    = "04-01",
        label     = "O2 (unrestricted)",
        overlay   = TRUE
      ),
      o2_postMOK = list(
        file      = "data/india_onset/O2_onset_full_timeseries_025x025.nc4",
        var_name  = "O2_onset",
        dim_names = c(lon = "lon", lat = "lat", year = "year"),
        direction = "onset",
        origin    = "04-01",
        label     = "O2 (restricted by MOK)",
        overlay   = FALSE
      )
    ),
    zlim = list(
      onset   = list(dev_expl = list(mean = c(0, 1), sd = NULL)),
      retreat = list(dev_expl = list(mean = c(0, 1), sd = NULL)),
      windows = list(
        "onset_doy1-240"     = list(chpt = list(mean = c(0, 240), sd = NULL)),
        "retreat_doy210-365" = list(chpt = list(mean = c(210, 365), sd = NULL))
      )
    ),
    shiny = list(default_lon = 77, default_lat = 25,
                 default_start = 2000, n_years_show = 25)
  ),

  ethiopia = list(
    label           = "Ethiopia",
    default_dataset = "chirps",
    datasets = list(
      # The folder is called CHIRPS_IMERG but holds CHIRPS only
      chirps = list(
        label     = "CHIRPS 0.25\u00b0",
        data_dir  = "data/ethiopia_onset/CHIRPS_IMERG",
        data_name = "CHIRPS",
        file_fmt  = "%d.nc",
        var_name  = "RAINFALL",
        dim_names = c(lon = "LONGITUDE", lat = "LATITUDE", time = "TIME")
      ),
      # IMERG regridded to the CHIRPS 0.25 degree grid; starts 2001 (the
      # partial year 2000, which starts on June 1, is not used)
      imerg = list(
        label     = "IMERG 0.25\u00b0",
        data_dir  = "data/ethiopia_onset/IMERG/0p25",
        data_name = "IMERG",
        file_fmt  = "imerg_%d_ethiopia_0p25.nc",
        var_name  = "precip",
        dim_names = c(lon = "lon", lat = "lat", time = "time")
      )
    ),
    map_regions = ethiopia_map_regions,
    shapefile   = "data/ethiopia_onset/manual_zones_woredas.shp",
    gold_standard = list(
      # ROMP onset from CHIRPS, 2000-2022, made from the yearly files in
      # data/ethiopia_onset/climatology_onset_doy_by_year by
      # scripts/combine_gold_standard.R.  Values are calendar day of year
      # (so origin "01-01"); onset is restricted to after May 15
      # (romp_mok), and cells with no detected onset are missing.
      romp = list(
        file      = "data/ethiopia_onset/onset_doy_2000-2022.nc",
        var_name  = "onset_doy",
        dim_names = c(lon = "lon", lat = "lat", year = "year"),
        direction = "onset",
        origin    = "01-01",
        label     = "ROMP (CHIRPS, after May 15)",
        overlay   = TRUE
      )
    ),
    zlim = list(
      onset   = list(),
      retreat = list(),
      windows = list(
        "onset_doy1-240" = list(chpt = list(mean = c(0, 180), sd = NULL))
      )
    ),
    shiny = list(default_lon = 38.5, default_lat = 9,
                 default_start = 2000, n_years_show = 25)
  )
)

# Model and analysis defaults (can be overridden on the command line).
analysis_defaults <- list(
  gamma_floor = 1,    # precip below this (mm) is raised to it before fitting
  min_seg     = 5,    # minimum days on each side of a changepoint
  spline_k    = 20    # basis size of the spline used for dev_full
)
