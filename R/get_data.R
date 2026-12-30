# Pull everything the story map needs and write four small files to data/.
# Run once from the repo root:  Rscript R/get_data.R   (or source() it in Positron)
#
#   data/stops.json      one row per stop: name, area, land cover, river km
#   data/route.json      the raindrop's path: coordinates + cumulative km
#   data/basins.geojson  upstream watershed at each stop
#   data/network.geojson all Marys River flowlines, for context
#
# Packages: install.packages(c("sf", "httr2", "dplyr", "jsonlite", "remotes"))
#           remotes::install_github("USEPA/StreamCatTools")

library(sf)
library(dplyr)

NLDI   <- "https://api.water.usgs.gov/nldi/linked-data/comid"
FABRIC <- "https://api.water.usgs.gov/fabric/pygeoapi/collections/nhdflowline_network/items"

# ---- The stops, upstream to downstream (NHDPlusV2 COMIDs) --------------------
# To change the story, edit this table. Every COMID must lie on the downstream
# path from the first one. Watersheds are measured at the END of each flowline.
stops <- tribble(
  ~comid,   ~name,
  23764833, "South Fork Rock Creek",
  23763931, "Rock Creek",
  23762939, "Greasy Creek",
  23762897, "Marys River below Greasy Creek",
  23762893, "Marys River below Muddy Creek",
  23762879, "Marys River at its mouth",
  23762877, "Willamette River at Corvallis"
) |>
  mutate(stop = row_number())

MARYS_MOUTH <- 23762879

# ---- Helpers -----------------------------------------------------------------
get_sf <- function(url, ...) {
  httr2::request(url) |>
    httr2::req_url_query(f = "json", ...) |>
    httr2::req_timeout(120) |>
    httr2::req_retry(max_tries = 4) |>
    httr2::req_perform() |>
    httr2::resp_body_string() |>
    read_sf()
}

# COMIDs found by navigating from a flowline ("DM" = downstream main stem,
# "UT" = upstream with tributaries)
navigate <- function(comid, mode, km) {
  x <- get_sf(sprintf("%s/%s/navigation/%s/flowlines", NLDI, comid, mode), distance = km)
  as.numeric(x$nhdplus_comid)
}

# NHDPlusV2 flowlines with attributes, 100 COMIDs per request
get_flowlines <- function(comids) {
  chunks <- split(comids, ceiling(seq_along(comids) / 100))
  lapply(chunks, function(ids) {
    get_sf(FABRIC,
           filter     = sprintf("comid IN (%s)", paste(ids, collapse = ",")),
           properties = "comid,gnis_name,streamorde,totdasqkm,pathlength",
           limit      = 1000)
  }) |>
    bind_rows()
}

get_basin <- function(comid) {
  b <- get_sf(sprintf("%s/%s/basin", NLDI, comid),
              simplified = "false", splitCatchment = "false") |>
    st_transform(5070) |>
    st_make_valid()
  # Tolerance scales with size: a few metres for a headwater, ~250 m for the Willamette
  tol <- sqrt(as.numeric(sum(st_area(b)))) / 400
  b |>
    st_simplify(dTolerance = tol, preserveTopology = TRUE) |>
    st_transform(4326) |>
    transmute(comid = comid)
}

write_geojson <- function(x, path) {
  st_write(x, path, delete_dsn = file.exists(path), quiet = TRUE,
           layer_options = c("COORDINATE_PRECISION=5", "RFC7946=YES"))
}

dir.create("data", showWarnings = FALSE)

# ---- 1. The raindrop's route -------------------------------------------------
message("1/4 Route")
route <- navigate(stops$comid[1], "DM", km = 60) |>
  get_flowlines() |>
  arrange(desc(pathlength))                       # pathlength = km to the river's end

missing <- setdiff(stops$comid, route$comid)
if (length(missing)) stop("Not on the downstream path: ", paste(missing, collapse = ", "))
route <- slice(route, seq_len(match(last(stops$comid), comid)))

# Join the flowlines (each digitized downstream) into one vertex table
verts <- lapply(seq_len(nrow(route)), function(i) {
  xy <- st_coordinates(route[i, ])[, c("X", "Y"), drop = FALSE]
  data.frame(comid = route$comid[i], lon = xy[, 1], lat = xy[, 2])
}) |>
  bind_rows() |>
  filter(row_number() == 1 | lon != lag(lon) | lat != lag(lat))

pts  <- st_as_sf(verts, coords = c("lon", "lat"), crs = 4326)
step <- as.numeric(st_distance(head(pts, -1), tail(pts, -1), by_element = TRUE)) / 1000
if (max(step) > 2) warning("Gap of ", round(max(step), 1), " km in the route: check flowline order")
verts$km <- c(0, cumsum(step))

jsonlite::write_json(
  list(coords = unname(as.matrix(round(verts[c("lon", "lat")], 5))), km = round(verts$km, 4)),
  "data/route.json", auto_unbox = TRUE, digits = NA
)

# ---- 2. Watersheds -----------------------------------------------------------
message("2/4 Watersheds")
basins <- lapply(stops$comid, get_basin) |>
  bind_rows() |>
  left_join(stops, by = "comid")
write_geojson(basins, "data/basins.geojson")

# ---- 3. Marys River stream network -------------------------------------------
message("3/4 Stream network")
network <- navigate(MARYS_MOUTH, "UT", km = 200) |>
  get_flowlines() |>
  transmute(comid, name = trimws(gnis_name), order = streamorde)
write_geojson(network, "data/network.geojson")

# ---- 4. StreamCat land cover (NLCD 2019, full upstream watershed) ------------
message("4/4 StreamCat land cover")
lc <- StreamCatTools::sc_get_nlcd(
  year = "2019", aoi = "ws",
  comid = paste(stops$comid, collapse = ","),
  showAreaSqKm = "true"
)
if (is.null(lc)) stop("StreamCat returned nothing: try again in a few minutes")

land_cover <- lc |>
  transmute(
    comid       = as.numeric(comid),
    area_km2    = wsareasqkm,
    conifer     = pctconif2019ws,
    forest      = pctconif2019ws + pctdecid2019ws + pctmxfst2019ws,
    shrub_grass = pctshrb2019ws + pctgrs2019ws,
    agriculture = pcthay2019ws + pctcrop2019ws,
    developed   = pcturbop2019ws + pcturblo2019ws + pcturbmd2019ws + pcturbhi2019ws,
    other       = pctow2019ws + pctwdwet2019ws + pcthbwet2019ws + pctbl2019ws + pctice2019ws
  )

stops_out <- stops |>
  left_join(land_cover, by = "comid") |>
  left_join(verts |> summarise(km = max(km), .by = comid), by = "comid")
if (anyNA(stops_out)) stop("Missing values for some stops: check stops_out")

jsonlite::write_json(stops_out, "data/stops.json", digits = 4, pretty = TRUE)

message("Done. Files in data/:")
print(file.info(list.files("data", full.names = TRUE))["size"])
print(as.data.frame(stops_out))
