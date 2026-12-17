# ============================================================
# STEP 1: Clean setup and locate project files
# ============================================================

rm(list = ls())

data_dir <- "C:/GEOG_576/Final_Project/data"
output_dir <- "C:/GEOG_576/Final_Project/outputs"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

required_packages <- c(
  "sf",
  "dplyr",
  "readr",
  "lubridate",
  "tidyr",
  "ggplot2",
  "av"
)

for (package_name in required_packages) {
  if (!requireNamespace(package_name, quietly = TRUE)) {
    install.packages(package_name)
  }
}

library(sf)
library(dplyr)
library(readr)
library(lubridate)
library(tidyr)
library(ggplot2)
library(av)

cat("Data folder:\n")
print(data_dir)

cat("\nFiles found in the data folder:\n")
all_files <- list.files(
  data_dir,
  recursive = TRUE,
  full.names = TRUE
)

print(all_files)

cat("\nOutput folder:\n")
print(output_dir)
# ============================================================
# STEP 2: Inspect source datasets
# ============================================================

gpkg_file <- file.path(data_dir, "reaches_routed.gpkg")

cat("GeoPackage layers:\n")
gpkg_layers <- st_layers(gpkg_file)
print(gpkg_layers)

cat("\nPrecipitation file columns:\n")
event_raw <- read_csv(
  file.path(
    data_dir,
    "event_with_effective_precipitation.csv.csv"
  ),
  show_col_types = FALSE
)

print(names(event_raw))
print(head(event_raw))

cat("\nDischarge file columns:\n")
discharge_raw <- read_csv(
  file.path(data_dir, "discharge_hourly.csv"),
  show_col_types = FALSE
)

print(names(discharge_raw))
print(head(discharge_raw))
# ============================================================
# STEP 3: Load and standardize all source data
# ============================================================

reaches <- st_read(
  gpkg_file,
  layer = "reaches_routed",
  quiet = TRUE
)

cat("Reach fields:\n")
print(names(reaches))

# Confirm the layer actually has spatial geometry
if (!inherits(reaches, "sf") ||
    is.null(st_geometry(reaches))) {
  stop("The reach layer does not contain geometry.")
}

# Create reach_id only if necessary
if (!"reach_id" %in% names(reaches)) {
  
  if ("arcid" %in% names(reaches)) {
    reaches$reach_id <- reaches$arcid
    
  } else if ("OBJECTID" %in% names(reaches)) {
    reaches$reach_id <- reaches$OBJECTID
    
  } else if ("objectid" %in% names(reaches)) {
    reaches$reach_id <- reaches$objectid
    
  } else {
    reaches$reach_id <- seq_len(nrow(reaches))
  }
}

required_reach_fields <- c(
  "reach_id",
  "strahler_order",
  "length_m",
  "elev_up_m",
  "elev_dn_m",
  "slope_dec"
)

missing_reach_fields <- setdiff(
  required_reach_fields,
  names(reaches)
)

if (length(missing_reach_fields) > 0) {
  stop(
    "Missing reach fields: ",
    paste(missing_reach_fields, collapse = ", ")
  )
}

reaches <- reaches |>
  mutate(
    reach_id = as.integer(reach_id),
    strahler_order = as.numeric(strahler_order),
    length_m = as.numeric(length_m),
    elev_up_m = as.numeric(elev_up_m),
    elev_dn_m = as.numeric(elev_dn_m),
    slope_dec = as.numeric(slope_dec)
  )

event <- event_raw |>
  transmute(
    time = parse_date_time(
      DATE,
      orders = c(
        "m/d/y H:M",
        "m/d/y H:M:S",
        "m/d/Y H:M",
        "m/d/Y H:M:S"
      ),
      tz = "UTC"
    ),
    precipitation_mm = as.numeric(`PRECIP(mm)`),
    effective_precipitation_mm = as.numeric(
      `effective_precip(mm)`
    )
  ) |>
  arrange(time)

discharge <- discharge_raw |>
  transmute(
    time = parse_date_time(
      time,
      orders = c(
        "m/d/Y H:M",
        "m/d/Y H:M:S",
        "m/d/y H:M",
        "m/d/y H:M:S"
      ),
      tz = "UTC"
    ),
    discharge_m3s = as.numeric(discharge_m3s)
  ) |>
  arrange(time)

if (any(is.na(event$time))) {
  stop("Some precipitation timestamps could not be read.")
}

if (any(is.na(discharge$time))) {
  stop("Some discharge timestamps could not be read.")
}

if (nrow(event) != 72) {
  stop("Expected 72 precipitation rows, found ", nrow(event))
}

if (nrow(discharge) != 72) {
  stop("Expected 72 discharge rows, found ", nrow(discharge))
}

if (!identical(event$time, discharge$time)) {
  stop("Precipitation and discharge timestamps do not match.")
}

cat("\nData successfully loaded.\n")
cat("Reach features:", nrow(reaches), "\n")
cat("Precipitation rows:", nrow(event), "\n")
cat("Discharge rows:", nrow(discharge), "\n")
cat("First time:", as.character(event$time[1]), "\n")
cat("Last time:", as.character(event$time[72]), "\n")
cat(
  "Positive effective precipitation values:",
  sum(event$effective_precipitation_mm > 0, na.rm = TRUE),
  "\n"
)
# ============================================================
# STEP 4: Check travel-time fields
# ============================================================

cat("Travel-time summary:\n")
print(summary(reaches$travel_time_hr))

cat("\nCumulative travel-time summary:\n")
print(summary(reaches$cumulative_time_hr))

cat("\nMaximum cumulative travel time:\n")
print(max(reaches$cumulative_time_hr, na.rm = TRUE))

cat("\nMain reach 2663:\n")
print(
  reaches |>
    st_drop_geometry() |>
    filter(reach_id == 2663) |>
    select(
      reach_id,
      from_node,
      to_node,
      length_m,
      travel_time_hr,
      cumulative_time_hr
    )
)

cat("\nMissing travel-time values:\n")
cat(
  sum(is.na(reaches$travel_time_hr)),
  "travel_time_hr values missing\n"
)

cat(
  sum(is.na(reaches$cumulative_time_hr)),
  "cumulative_time_hr values missing\n"
)
# ============================================================
# STEP 5: Calibrate travel times to observed gage discharge
# ============================================================

# Beginning of effective precipitation
storm_start <- event$time[
  which(event$effective_precipitation_mm > 0)[1]
]

# Pre-storm discharge baseline
baseline_discharge <- median(
  discharge$discharge_m3s[1:5],
  na.rm = TRUE
)

# Peak observed discharge
peak_discharge <- max(
  discharge$discharge_m3s,
  na.rm = TRUE
)

# Define the beginning of the observed gage response
response_threshold <- baseline_discharge +
  0.05 * (peak_discharge - baseline_discharge)

response_index <- which(
  discharge$discharge_m3s >= response_threshold
)[1]

gage_response_time <- discharge$time[response_index]

# Observed time from effective rainfall to gage response
target_travel_time_hr <- as.numeric(
  difftime(
    gage_response_time,
    storm_start,
    units = "hours"
  )
)

# Current travel time of the main downstream reach
main_reach_time_hr <- reaches |>
  st_drop_geometry() |>
  filter(reach_id == 2663) |>
  pull(cumulative_time_hr)

if (length(main_reach_time_hr) != 1 ||
    is.na(main_reach_time_hr)) {
  stop("Could not find cumulative travel time for reach 2663.")
}

if (target_travel_time_hr <= 0) {
  stop(
    "The calculated gage response time is not after the storm start."
  )
}

# Compress the existing network timing proportionally
travel_time_scale <- target_travel_time_hr /
  main_reach_time_hr

reaches <- reaches |>
  mutate(
    cumulative_time_hr_original = cumulative_time_hr,
    cumulative_time_hr =
      cumulative_time_hr_original * travel_time_scale
  )

cat("Storm start:\n")
print(storm_start)

cat("\nGage response time:\n")
print(gage_response_time)

cat(
  "\nTarget travel time:",
  round(target_travel_time_hr, 2),
  "hours\n"
)

cat(
  "Original main-reach travel time:",
  round(main_reach_time_hr, 2),
  "hours\n"
)

cat(
  "Travel-time scale factor:",
  round(travel_time_scale, 5),
  "\n"
)

cat("\nCalibrated main reach:\n")
print(
  reaches |>
    st_drop_geometry() |>
    filter(reach_id == 2663) |>
    select(
      reach_id,
      cumulative_time_hr_original,
      cumulative_time_hr
    )
)

cat(
  "\nMaximum calibrated travel time:",
  round(
    max(reaches$cumulative_time_hr, na.rm = TRUE),
    2
  ),
  "hours\n"
)
# ============================================================
# STEP 6: Build complete routing table
# ============================================================

# Confirm every reach has one unique ID
if (n_distinct(reaches$reach_id) != nrow(reaches)) {
  stop("Reach IDs are not unique.")
}

# Store only the reach information needed for routing
reach_attributes <- reaches |>
  st_drop_geometry() |>
  select(
    reach_id,
    strahler_order,
    cumulative_time_hr
  )

# Create every combination of 72 times and 25,798 reaches
routing_state <- tidyr::expand_grid(
  display_time = event$time,
  reach_id = reaches$reach_id
) |>
  left_join(
    reach_attributes,
    by = "reach_id"
  ) |>
  mutate(
    source_time = display_time -
      cumulative_time_hr * 60 * 60
  )

# Interpolate effective precipitation at each reach's source time
event_time_numeric <- as.numeric(event$time)
source_time_numeric <- as.numeric(routing_state$source_time)

routing_state$effective_precipitation_mm <- approx(
  x = event_time_numeric,
  y = event$effective_precipitation_mm,
  xout = source_time_numeric,
  rule = 1
)$y

# Times before the storm have no precipitation
routing_state$effective_precipitation_mm[
  is.na(routing_state$effective_precipitation_mm)
] <- 0

# The routed pulse equals the effective precipitation
routing_state$pulse_value_mm <-
  routing_state$effective_precipitation_mm

# Verify the table is complete
expected_rows <- nrow(reaches) * nrow(event)

if (nrow(routing_state) != expected_rows) {
  stop(
    "Routing table has ",
    nrow(routing_state),
    " rows, but should have ",
    expected_rows,
    " rows."
  )
}

records_per_reach <- table(routing_state$reach_id)

if (length(unique(records_per_reach)) != 1 ||
    unique(records_per_reach) != nrow(event)) {
  stop("Each reach does not have exactly 72 records.")
}

if (any(is.na(routing_state$display_time))) {
  stop("Display timestamps contain missing values.")
}

if (any(is.na(routing_state$source_time))) {
  stop("Source timestamps contain missing values.")
}

# Save in R's native format so Excel cannot truncate it
saveRDS(
  routing_state,
  file.path(
    output_dir,
    "routing_state_complete.rds"
  )
)

cat("Routing table created successfully.\n")
cat("Rows:", nrow(routing_state), "\n")
cat("Expected rows:", expected_rows, "\n")
cat("Records per reach:", unique(records_per_reach), "\n")
cat(
  "Positive pulse records:",
  sum(routing_state$pulse_value_mm > 0, na.rm = TRUE),
  "\n"
)
cat(
  "Maximum pulse:",
  max(routing_state$pulse_value_mm, na.rm = TRUE),
  "mm\n"
)




# ============================================================
# STEP 7: Frames with Strahler-order stream widths
# ============================================================

library(sf)

preview_only <- FALSE

frame_dir <- file.path(
  output_dir,
  "frames"
)

dir.create(
  frame_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Delete old frames when regenerating the full animation
old_frames <- list.files(
  frame_dir,
  pattern = "^frame_[0-9]+\\.png$",
  full.names = TRUE
)

if (length(old_frames) > 0) {
  unlink(old_frames)
}

pulse_max <- max(
  routing_state$pulse_value_mm,
  na.rm = TRUE
)

blue_gradient <- colorRampPalette(
  c(
    "#D9F2FF",
    "#8DD3F2",
    "#4BA8D1",
    "#1769AA",
    "#08306B"
  )
)(256)

no_flow_color <- "#A6A6A6"

# Stream widths for Strahler orders 1 through 7
strahler_widths <- c(
  0.55,
  0.85,
  1.20,
  1.60,
  2.05,
  2.50,
  2.95
)

strahler_values <- pmax(
  1,
  pmin(
    7,
    round(as.numeric(reaches$strahler_order))
  )
)

base_stream_widths <- strahler_widths[
  strahler_values
]

frame_times <- event$time

frames_to_make <- if (preview_only) {
  1
} else {
  seq_along(frame_times)
}

discharge_ylim <- c(
  0,
  max(discharge$discharge_m3s, na.rm = TRUE) * 1.10
)

precip_ylim <- c(
  0,
  max(event$precipitation_mm, na.rm = TRUE) * 1.10
)

for (frame_number in frames_to_make) {
  
  current_time <- frame_times[frame_number]
  
  current_state <- routing_state[
    routing_state$display_time == current_time,
  ]
  
  if (nrow(current_state) != nrow(reaches)) {
    stop(
      "Frame ",
      frame_number,
      " does not contain one record for every reach."
    )
  }
  
  pulse_by_reach <- current_state$pulse_value_mm[
    match(
      reaches$reach_id,
      current_state$reach_id
    )
  ]
  
  if (any(is.na(pulse_by_reach))) {
    stop(
      "Missing pulse values in frame ",
      frame_number
    )
  }
  
  active_reaches <- pulse_by_reach > 0
  
  # Gray no-flow streams and blue active streams
  stream_colors <- rep(
    no_flow_color,
    length(pulse_by_reach)
  )
  
  if (any(active_reaches)) {
    
    color_position <- round(
      1 +
        (pulse_by_reach[active_reaches] / pulse_max) *
        255
    )
    
    color_position <- pmax(
      1,
      pmin(256, color_position)
    )
    
    stream_colors[active_reaches] <-
      blue_gradient[color_position]
  }
  
  # Active streams are slightly emphasized,
  # while width still represents Strahler order
  stream_line_widths <- base_stream_widths
  
  stream_line_widths[active_reaches] <-
    stream_line_widths[active_reaches] * 1.15
  
  frame_file <- file.path(
    frame_dir,
    sprintf("frame_%03d.png", frame_number)
  )
  
  # 17 x 11 inch landscape format
  png(
    filename = frame_file,
    width = 17 * 120,
    height = 11 * 120,
    res = 120,
    bg = "white"
  )
  
  # ----------------------------------------------------------
  # WATERSHED MAP — LEFT
  # ----------------------------------------------------------
  
  par(
    fig = c(0.025, 0.64, 0.17, 0.95),
    mar = c(0.7, 0.7, 4.8, 0.7),
    xpd = FALSE,
    new = FALSE
  )
  
  plot(
    st_geometry(reaches),
    col = stream_colors,
    lwd = stream_line_widths,
    axes = FALSE,
    main = ""
  )
  
  box(
    which = "plot",
    lwd = 1.6,
    col = "#333333"
  )
  
  mtext(
    "Carmel River Storm Pulse Stream Network",
    side = 3,
    line = 3.2,
    adj = 0,
    font = 2,
    cex = 1.40
  )
  
  mtext(
    "Adam Dennison",
    side = 3,
    line = 1.9,
    adj = 0,
    cex = 1.05
  )
  
  mtext(
    format(
      current_time,
      "%Y-%m-%d %H:%M UTC"
    ),
    side = 3,
    line = 0.7,
    adj = 0,
    cex = 0.95
  )
  
  # ----------------------------------------------------------
  # OBSERVED DISCHARGE — UPPER RIGHT
  # ----------------------------------------------------------
  
  par(
    fig = c(0.66, 0.975, 0.54, 0.90),
    mar = c(3.5, 4.8, 3.2, 1.5),
    xpd = FALSE,
    new = TRUE
  )
  
  plot(
    discharge$time,
    discharge$discharge_m3s,
    type = "l",
    lwd = 2.2,
    col = "#2166AC",
    xlim = range(frame_times),
    ylim = discharge_ylim,
    xlab = "Time",
    ylab = "m³/s",
    main = "Observed Discharge",
    cex.main = 1.05,
    cex.axis = 0.90,
    cex.lab = 0.95
  )
  
  abline(
    v = current_time,
    col = "#C62828",
    lwd = 2
  )
  
  # ----------------------------------------------------------
  # HOURLY PRECIPITATION — LOWER RIGHT
  # ----------------------------------------------------------
  
  par(
    fig = c(0.66, 0.975, 0.16, 0.52),
    mar = c(4.2, 4.8, 3.2, 1.5),
    xpd = FALSE,
    new = TRUE
  )
  
  plot(
    event$time,
    event$precipitation_mm,
    type = "h",
    lwd = 5,
    col = "#555555",
    xlim = range(frame_times),
    ylim = precip_ylim,
    xlab = "Time",
    ylab = "mm",
    main = "Hourly Precipitation",
    cex.main = 1.05,
    cex.axis = 0.90,
    cex.lab = 0.95
  )
  
  abline(
    v = current_time,
    col = "#C62828",
    lwd = 2
  )
  
  # ----------------------------------------------------------
  # COMBINED LEGEND — BOTTOM
  # ----------------------------------------------------------
  
  par(
    fig = c(0.025, 0.975, 0.025, 0.13),
    mar = c(0, 0, 0, 0),
    xpd = FALSE,
    new = TRUE
  )
  
  plot.new()
  
  plot.window(
    xlim = c(0, 1),
    ylim = c(0, 1)
  )
  
  # Color legend title
  text(
    0.54,
    0.92,
    "Routed Effective-Precipitation Pulse",
    font = 2,
    cex = 0.95
  )
  
  # No-flow swatch
  rect(
    0.035,
    0.62,
    0.055,
    0.78,
    col = no_flow_color,
    border = NA
  )
  
  text(
    0.065,
    0.70,
    "No flow",
    adj = 0,
    cex = 0.75
  )
  
  # Continuous blue gradient
  gradient_x <- seq(
    0.15,
    0.94,
    length.out = 256
  )
  
  for (i in 1:255) {
    rect(
      gradient_x[i],
      0.62,
      gradient_x[i + 1],
      0.78,
      col = blue_gradient[i],
      border = NA
    )
  }
  
  rect(
    0.15,
    0.62,
    0.94,
    0.78,
    border = "#333333",
    lwd = 0.8
  )
  
  legend_values <- seq(
    0,
    pulse_max,
    length.out = 5
  )
  
  legend_positions <- seq(
    0.15,
    0.94,
    length.out = 5
  )
  
  segments(
    legend_positions,
    0.60,
    legend_positions,
    0.55,
    col = "#333333"
  )
  
  text(
    legend_positions,
    0.47,
    sprintf("%.2f mm", legend_values),
    cex = 0.73
  )
  
  # Strahler-order legend title
  text(
    0.50,
    0.30,
    "Strahler order shown by stream width",
    font = 2,
    cex = 0.85
  )
  
  order_positions <- seq(
    0.10,
    0.90,
    length.out = 7
  )
  
  for (order_number in 1:7) {
    
    segments(
      order_positions[order_number] - 0.025,
      0.15,
      order_positions[order_number] + 0.025,
      0.15,
      col = "#555555",
      lwd = strahler_widths[order_number]
    )
    
    text(
      order_positions[order_number],
      0.055,
      paste("Order", order_number),
      cex = 0.68
    )
  }
  
  dev.off()
  
  cat(
    "Created frame ",
    frame_number,
    " of ",
    length(frames_to_make),
    "\n",
    sep = ""
  )
}

cat("\nFrame generation complete.\n")
cat("Frames created:", length(frames_to_make), "\n")
cat("Saved to:", frame_dir, "\n")

# ============================================================
# VALIDATE PNG FRAMES AND EXPORT MP4
# ============================================================

if (!requireNamespace("png", quietly = TRUE)) {
  install.packages("png")
}

library(av)
library(png)

frame_dir <- "C:/GEOG_576/Final_Project/outputs/frames"

mp4_file <- paste0(
  "C:/GEOG_576/Final_Project/outputs/",
  "carmel_river_storm_pulse.mp4"
)

frame_files <- list.files(
  frame_dir,
  pattern = "^frame_[0-9]+\\.png$",
  full.names = TRUE
)

frame_numbers <- as.numeric(
  sub(
    "frame_([0-9]+)\\.png",
    "\\1",
    basename(frame_files)
  )
)

frame_files <- frame_files[
  order(frame_numbers)
]

if (length(frame_files) != 72) {
  stop(
    "Expected 72 PNG frames, but found ",
    length(frame_files),
    "."
  )
}

# Check that every PNG can be read
valid_frames <- vapply(
  frame_files,
  function(file_name) {
    tryCatch(
      {
        image <- png::readPNG(file_name)
        length(dim(image)) >= 3
      },
      error = function(e) {
        FALSE
      }
    )
  },
  logical(1)
)

if (!all(valid_frames)) {
  stop(
    "These frames cannot be read:\n",
    paste(
      basename(frame_files[!valid_frames]),
      collapse = "\n"
    )
  )
}

# Confirm all images have identical dimensions
first_image <- png::readPNG(frame_files[1])
first_dimensions <- dim(first_image)

same_dimensions <- vapply(
  frame_files,
  function(file_name) {
    identical(
      dim(png::readPNG(file_name)),
      first_dimensions
    )
  },
  logical(1)
)

if (!all(same_dimensions)) {
  stop("The PNG frames do not all have identical dimensions.")
}

# Remove any incomplete output
if (file.exists(mp4_file)) {
  unlink(mp4_file)
}

# Convert to MP4 using a standard video pixel format
av_encode_video(
  input = frame_files,
  output = mp4_file,
  framerate = 4,
  codec = "libx264",
  vfilter = "format=yuv420p",
  verbose = TRUE
)

if (!file.exists(mp4_file)) {
  stop("The MP4 was not created.")
}

cat("\nMP4 created successfully:\n")
cat(mp4_file, "\n")