#matchup.R
#Author: Emanuele Spirito @ CNR-IREA
#Contributions: Gabriele Candiani, Lorenzo Parigi, Monica Pepe, Mirco Boschetti, Vittorio Brando
#Year: 2025
#Purpose: create matchup between hypstar station and satellite data

#merge_already_downloaded ----
merge_already_downloaded <- function(output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/",
                                     pattern){
  list_of_files <- list.files(path = output_directory, pattern = pattern, full.names = T)
  dates_file <- lapply(tools::file_path_sans_ext(basename(list_of_files)),
                       function(x){return(data.frame(start_date = as.Date(strsplit(x,"_")[[1]][[5]]),
                                                     end_date = as.Date(strsplit(x,"_")[[1]][[7]]),
                                                     file_path = paste0(output_directory,x,".csv")))}) |>
    tidytable::bind_rows()
  end_dates <- dates_file |> tidytable::select(end_date, file_path) |> tidytable::rename(begin = file_path)
  start_dates <- dates_file |> tidytable::select(start_date, file_path) |> tidytable::rename(end = file_path)
  
  #merge one per call -> the merge will be a contiguous merge or an overlap merge. We first check for all contiguous merge 
  #and then we go over overlap merge
  
  #check all contiguous
  
  
  #recursive call (end up with a change and then change again until all merges have ended)
}

#search_for_already_downloaded ----
search_for_already_downloaded <- function(date_start,
                                          date_end,
                                          output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/",
                                          pattern){
  list_of_files <- list.files(path = output_directory, pattern = pattern, full.names = T)
  
  if(!identical(list_of_files,character(0))){
    #check if there is a single file covering the needed period
    dates_file <- lapply(tools::file_path_sans_ext(basename(list_of_files)),
                    function(x){return(data.frame(start_date = as.Date(strsplit(x,"_")[[1]][[5]]),
                                                  end_date = as.Date(strsplit(x,"_")[[1]][[7]]),
                                                  file_path = paste0(output_directory,x,".csv")))}) |>
      tidytable::bind_rows() |>
      tidytable::mutate(search_start = as.Date(date_start), search_end = as.Date(date_end)) |>
      tidytable::rowwise() |>
      tidytable::mutate(filtro = (search_start >= start_date & search_end <= end_date)) |>
      tidytable::ungroup() |>
      tidytable::filter(filtro) |>
      tidytable::mutate(date_diff = end_date - start_date) |>
      tidytable::arrange(date_diff)
    
    if(nrow(dates_file)>0){
      filter_file <- tidytable::fread(dates_file$file_path[[1]]) |> 
        tidytable::filter(date >= date_start & date <= date_end)
    }else{
      filter_file <- NULL
    }
  }else{
    filter_file <- NULL
  }
  
  return(filter_file)
}

#get_hypstar_data ----
get_hypstar_data <- function(date_start,
                             date_end,
                             level,
                             home_path_l2a = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/PROCESSED",
                             home_path_l2b = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/PROCESSED_L2B",
                             bands_HYP = get_bands_station("HYPSTAR_JDS"),
                             filename = NULL,
                             output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/"){
  
  print(paste0("Retrieving HYPSTAR data from ", date_start, " to ", date_end))
  
  dates <- search_for_already_downloaded(date_start = date_start,
                                date_end = date_end,
                                output_directory = output_directory,
                                pattern = paste0("hypstar",level,"_data_from"))
  
  if(!is.null(dates)){
    print("Found already extracted file")
    if(nrow(dates) > 0){
      return(dates)
    }else{
      return(NULL)
    }
  }
  
  if(level == "L2A"){
    home_path <- home_path_l2a
    
    full_list <- data.table::data.table(folder_name = list.dirs(home_path, recursive = FALSE, full.names = FALSE))
    
    folder_list  <- full_list |> tidytable::mutate(date = as.Date(substr(folder_name, 4, 11), format = "%Y%m%d"),
                                                   time = substr(folder_name, 12, 20)) |>
      tidytable::filter(date >= date_start,
                        date <= date_end)
  }else if(level == "L2B"){
    home_path <- home_path_l2b
    
    folder_list <- data.table::data.table(folder_name = list.files(home_path, recursive = FALSE, full.names = F, pattern = "L2B_REF")) |>
      tidytable::mutate(date = as.Date(substr(basename(folder_name),26,33),format = "%Y%m%d"),
                        time = paste0("T",substr(basename(folder_name),35,38),"00")) |>
      tidytable::filter(date >= date_start,
                        date <= date_end)
  }else{
    stop(paste0("Level ", level, " not found amongst repository levels."))
  }
  
  
  hyp_function <- function(row_n, folder_list, home_path, bands_HYP, level){
    folder_name <- folder_list$folder_name[row_n]
    date <- folder_list$date[row_n] 
    time <- folder_list$time[row_n] 
    
    if(level == "L2A"){
      file_list <- list.files(paste0(home_path, "/", folder_name), pattern = "L2A_REF", 
                              full.names = TRUE)
    }else if(level == "L2B"){
      file_list <- paste0(home_path,"/",folder_name)
    }else{
     stop("NAN") 
    }
    
    
    if (length(file_list) == 0) {
      return(NULL)
    }
    
    ncin <- ncdf4::nc_open(file_list)
    
    hyp_ref <- ncdf4::ncvar_get(ncin, "reflectance")
    hyp_std <- ncdf4::ncvar_get(ncin, "std_reflectance")
    hyp_u_rel_random <- ncdf4::ncvar_get(ncin, "u_rel_random_reflectance")
    hyp_u_rel_systematic <- ncdf4::ncvar_get(ncin, "u_rel_systematic_reflectance")
    hyp_u_err_corr_systematic <- ncdf4::ncvar_get(ncin, "err_corr_systematic_reflectance")
    hyp_wvl  <- ncdf4::ncvar_get(ncin, "wavelength")
    hyp_vaa <-ncdf4::ncvar_get(ncin, "viewing_azimuth_angle")
    hyp_paa   <-ncdf4::ncvar_get(ncin, "pointing_azimuth_angle")
    hyp_vza  <-ncdf4::ncvar_get(ncin, "viewing_zenith_angle")
    hyp_sza <- ncdf4::ncvar_get(ncin, "solar_zenith_angle")
    hyp_saa <- ncdf4::ncvar_get(ncin, "solar_azimuth_angle")
    hyp_fwhm <- ncdf4::ncvar_get(ncin, "bandwidth")
    hyp_series_id <- ncdf4::ncvar_get(ncin, "series_id")
    
    if(is.na(ncol(hyp_ref))){
      hyp_ref <- data.table::data.table(hyp_ref) |> t()
      hyp_std <- data.table::data.table(hyp_std) |> t()
      hyp_u_rel_random <- data.table::data.table(hyp_u_rel_random) |> t()
      hyp_u_rel_systematic <- data.table::data.table(hyp_u_rel_systematic) |> t()
    }
    
    complete_ref <- data.table::data.table(date = date,
                                           time = time,
                                           VZA = hyp_vza,
                                           VAA = hyp_vaa,
                                           PAA = hyp_paa,
                                           SZA = hyp_sza,
                                           SAA = hyp_saa) |>
      tidytable::bind_cols(hyp_ref |> 
                             data.table::data.table() |>
                             `names<-`(paste0("B", 1:1554)) ) |>
      tidytable::mutate(tidytable::across(c(VZA, VAA, PAA, SZA, SAA), ~round(.x)))
    
    complete_ref_long <- pivoting_longer_function(df = complete_ref, 
                                                  bands = bands_HYP) 
    
    complete_std <- data.table::data.table(date = date,
                                           time = time,
                                           VZA = hyp_vza,
                                           VAA = hyp_vaa,
                                           PAA = hyp_paa,
                                           SZA = hyp_sza,
                                           SAA = hyp_saa) |>
      tidytable::bind_cols(hyp_std |> 
                             data.table::data.table() |> 
                             `names<-`(paste0("B", 1:1554)) ) |>
      tidytable::mutate(tidytable::across(c(VZA, VAA, PAA, SZA, SAA), ~round(.x)))
    
    complete_std_long <- pivoting_longer_function(df = complete_std,
                                                  bands = bands_HYP) |>
      tidytable::rename(std = Ref)
    
    complete_u_rel_random <- data.table::data.table(date = date,
                                                    time = time,
                                                    VZA = hyp_vza,
                                                    VAA = hyp_vaa,
                                                    PAA = hyp_paa,
                                                    SZA = hyp_sza,
                                                    SAA = hyp_saa) |>
      tidytable::bind_cols(hyp_u_rel_random |>
                             data.table::data.table() |>
                             `names<-`(paste0("B", 1:1554)) ) |>
      tidytable::mutate(across(c(VZA, VAA, PAA, SZA, SAA), ~round(.x)))
    
    complete_u_rel_random_long <- pivoting_longer_function(df = complete_u_rel_random,
                                                           bands = bands_HYP) |>
      tidytable::rename(u_rel_random = Ref)|>
      tidytable::mutate(u_rel_random = u_rel_random*0.01)
    
    complete_u_rel_systematic <- data.table::data.table(date = date,
                                                        time = time,
                                                        VZA = hyp_vza,
                                                        VAA = hyp_vaa,
                                                        PAA = hyp_paa,
                                                        SZA = hyp_sza,
                                                        SAA = hyp_saa) |>
      tidytable::bind_cols(hyp_u_rel_systematic |>
                             data.table::data.table() |>
                             `names<-`(paste0("B", 1:1554)) ) |>
      tidytable::mutate(across(c(VZA, VAA, PAA, SZA, SAA), ~round(.x)))
    
    complete_u_rel_systematic_long <- pivoting_longer_function(df = complete_u_rel_systematic,
                                                               bands = bands_HYP) |>
      tidytable::rename(u_rel_systematic = Ref) |>
      tidytable::mutate(u_rel_systematic = u_rel_systematic*0.01) #rescale factor
    
    #error correlation between HYPSTAR bands
    # complete_err_corr_systematic <- data.table::data.table(date = date,
    #                                                     time = time,
    #                                                     VZA = hyp_vza,
    #                                                     VAA = hyp_vaa,
    #                                                     PAA = hyp_paa,
    #                                                     SZA = hyp_sza,
    #                                                     SAA = hyp_saa) |>
    #   tidytable::bind_cols(hyp_u_err_corr_systematic |>
    #                          data.table::data.table() |>
    #                          `names<-`(paste0("B", 1:1554)) ) |>
    #   tidytable::mutate(across(c(VZA, VAA, PAA, SZA, SAA), ~round(.x))) 
    # 
    # complete_err_corr_systematic_long <- pivoting_longer_function(df = complete_err_corr_systematic,
    #                                                            bands = bands_HYP) |>
    #   tidytable::rename(err_corr_systematic = Ref) |>
    #   tidytable::mutate(err_corr_systematic = err_corr_systematic*0.01) #rescale factor
    
    complete_DB <- complete_ref_long |> tidytable::left_join(complete_std_long) |>
      tidytable::left_join(complete_u_rel_random_long) |> tidytable::left_join(complete_u_rel_systematic_long) |>
      #tidytable::left_join(complete_err_corr_systematic_long) |>
      tidytable::mutate(u_rand = u_rel_random*Ref,
                        u_sys = u_rel_systematic*Ref) |>
      tidytable::select(-c(u_rel_random,u_rel_systematic))
    
    return(complete_DB)
    
  }
  
  # print("start_reading")
  
  res <- mirai::mirai_map(1:nrow(folder_list), function(x){return(hyp_function(x,folder_list,home_path,bands_HYP,level))}, 
                          hyp_function = hyp_function, 
                          folder_list = folder_list, 
                          home_path = home_path, 
                          bands_HYP = bands_HYP,
                          level = level,
                          pivoting_longer_function = pivoting_longer_function)[] |> tidytable::bind_rows() 
  
  # max value @ 836 nm < 6000
  filtered <- res |>
    tidytable::mutate(validate_B1000 = ifelse(bands == "B1000" & Ref > 6000,1,-1)) |> 
    tidytable::group_by(date,time,VZA,VAA,SAA,SZA,PAA) |>
    tidytable::mutate(max_validate_B1000 = max(validate_B1000)) |>
    tidytable::ungroup() |>
    tidytable::filter(max_validate_B1000 < 0) |>
    tidytable::select(-max_validate_B1000,-validate_B1000) |>
    tidytable::mutate(level = level)
  
  #scale data
  # scaled <- filtered |> mutate(Ref = Ref/10000, std = std/10000,
  #                               u_rel_random = u_rel_random/10000,
  #                               u_rel_systematic = u_rel_systematic/10000)
  # 
  #remove PAA and convert time
  output <- filtered  |> tidytable::select(-PAA, -u_rand, -u_sys) |> #al momento li tolgo 
    tidytable::mutate(time = substring(time,2,8)) |>
    tidytable::mutate(time = sub("\\s+$", "", gsub('(.{2})', '\\1:', time))) |>
    tidytable::mutate(time = hms::as_hms(substring(time,1,8))) |>
    tidytable::mutate(hyp_sensor = "JSIT")
  
  if(is.null(filename)){
    save_function(output, paste0("hypstar", level,"_data_from_", date_start, "_to_", date_end, ".csv"), output_directory)
  }else{
    save_function(output, filename, output_directory)
  }
  
  return(output)
}

#hypstar_spectral_resampling ----
hypstar_spectral_resampling <- function(dataset_res, #station data
                                        sat_sensor, #which satellite sensor to resample to
                                        bands_HYP = get_bands_station("HYPSTAR_JDS")){
  # library(tidytable)
  
  bands_sensor <- get_bands_sat(substr(sat_sensor,1,2))
  
  if(substr(sat_sensor,1,2) == "En"){
    sensor_mode <- "FWHM"
    which_bands <- paste0("B",1:166)
  }
  if(substr(sat_sensor,1,2) == "PR"){
    sensor_mode <- "FWHM"
    which_bands <- paste0("B",1:151)
  }
  if(substr(sat_sensor,1,2) == "S2"){
    sensor_mode <- "SRF"
    which_bands <- c("B2","B3","B4","B5","B6","B7","B8","B8A","B11","B12")
  }
  if(!(substr(sat_sensor,1,2) %in% c("PR","En","S2"))){
    print("ERRORE in spectral resampling")
  }
  
  source("//10.0.1.243/nr_working/emanuele/Progetto_JSIT/JSIT-hypstar/F01_Spectral_Resampling_V02.R")
  # library(tidytable)
  origin_band_centers <- sort(unique(bands_HYP$wvl))
  
  #Crea la matrice di ricampionamento
  SRF_sat <- suppressWarnings(SRF_adapter(origin_band_centers = origin_band_centers,
                                            mode = as.character(sensor_mode),
                                            sensor = as.character(sat_sensor),
                                            ref_folder = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/config_data")[,which_bands])
  
  #Eseguo il ricampionamento
  unpivoted_res <- pivoting_wider_function(unpivoted_with_bands = T,
                          output_pivoted = F,
                          df = dataset_res)
  
  band_variables <- names(unpivoted_res)[grepl(x = names(unpivoted_res), pattern = "^B.*")]
  
  file_resampled <- dataframe_resampler(total_df = unpivoted_res, 
                                        band_variables = band_variables, #qui serve il nome che le bande hanno nel file originale
                                        SRF = SRF_sat) 
  
  file_pivoted <- pivoting_longer_function(df = file_resampled,
                                             bands = bands_sensor)
  
  # detach("package:tidytable", unload = TRUE)
  
  return(file_pivoted)
  
}

#pixel_aggregation_function ----
pixel_aggregation_function <- function(aggregation_type, #choose between "mean" and "weight"
                                       raster, 
                                       polygon,
                                       number_closest_pixels){
  pixel_extraction <- terra::extract(raster, polygon, xy = T, touches = T) |>
    tidytable::select(-ID) |>
    tidytable::mutate(x_hyp = polygon$X, y_hyp = polygon$y) |>
    tidytable::mutate(distance = sqrt((x-x_hyp)^2 + (y-y_hyp)^2)) |>
    tidytable::arrange(distance) |>
    tidytable::filter(tidytable::row_number() <= number_closest_pixels) |>
    tidytable::select(-c(x,y,x_hyp,y_hyp)) |>
    `names<-`(c("value","distance")) 
  
  if(aggregation_type == "mean"){
    #here we perform the simple mean using all the max_number_of_pixels closest pixels  
    pixel_aggregation <- pixel_extraction |>
      tidytable::select(-distance) |>
      tidytable::summarise(sd = sd(value, na.rm = T), mean = mean(value, na.rm=T))
  }else if(aggregation_type == "weight"){
    #here we perform the weighted mean using all the max_number_of_pixels closest pixels
    pixel_aggregation <- pixel_extraction |>
      tidytable::summarise(mean = weighted.mean(x = value, w = 1/distance, na.rm=T),
                           sd = sd(value, na.rm = T))
  }else{
    stop("Error, choose an aggregation_type among 'mean' and 'weight'.")
  }
  
  return(pixel_aggregation)
}

#get_sat_date ----
get_sat_date <- function(satellite,product_path){
  if(satellite == "S2"){
    return(as.Date(substring(basename(product_path),8,15),"%Y%m%d"))
  }
    
  if(satellite == "PRS"){
    read_angle_and_time <- read.csv(list.files(path = product_path,
                                               pattern = "all_angles_file.csv",
                                               full.names = T,
                                               recursive = T))
    return(as.Date(substring(read_angle_and_time$date, 1,10),"%Y-%m-%d"))
  }
  if(satellite == "En"){
    return(as.Date(substring(basename(product_path),30,37),"%Y%m%d"))
  }
}

#get_sat_time ----
get_sat_time <- function(satellite,product_path){
  if(satellite == "S2"){
    return(hms::as_hms(substring(sub("\\s+$", "", gsub('(.{2})', '\\1:',substring(basename(product_path),17,22))),1,8)))
  }
  
  if(satellite == "PRS"){
    read_angle_and_time <- read.csv(list.files(path = product_path,
                                               pattern = "all_angles_file.csv",
                                               full.names = T,
                                               recursive = T))
    return(hms::as_hms(substring(read_angle_and_time$date, 12,19)))
  }
  
  if(satellite == "En"){
    return(hms::as_hms(substring(sub("\\s+$", "", gsub('(.{2})', '\\1:', substring(basename(product_path),39,44))),1,8)))
    
  }
    
}

#get_sat_sensor_ID ----
get_sat_sensor_ID <- function(satellite,product_path){
  if(satellite == "S2"){
    return(substring(basename(product_path),24,26))
  }
  
  if(satellite == "PRS"){
    return("PRISMA")
  }
  
  if(satellite == "En"){
    return("EnMAP")
  }
  
  stop("Error, not valid satellite")
}

#get_sat_bands_list_and_names ----
get_sat_bands_list_and_names <- function(satellite,product_path){
  if(satellite == "S2"){
    list_of_tifs <- list.files(product_path, full.names = T, recursive = T,
                               pattern = "\\.tif$")
    
    bands <- list_of_tifs[!stringr::str_detect(list_of_tifs, "mask")]
    
    list_of_rasters <- lapply(bands, terra::rast)
    
    extract_names <- stringr::str_match(bands, "m_\\s*(.*?)\\s*.tif")[,2]
    
    return(list(list_of_rasters,extract_names))
  }
  
  if(satellite == "PRS"){
    if(grepl(pattern = "L1", product_path)){
      search_for = "CARST"
    }else if(grepl(pattern = "L2", product_path)){
      search_for = "CRST"
    }
    image_path <- list.files(product_path, full.names = T, recursive = T, pattern = paste0("\\",search_for,".tif$"))
    
    print(image_path)
    
    image <- terra::rast(image_path)
    
    list_of_rasters <- lapply(1:terra::nlyr(image), function(x){return(image[[x]])})
    
    extract_names <- unlist(lapply(strsplit(names(image)," "), function(x){return(x[[1]])}))
    
    return(list(list_of_rasters,extract_names))
  }
  
  if(satellite == "En"){
    print(product_path)
    
    image_path <- list.files(paste0(product_path, "/"), full.names = T, recursive = T,
                             pattern = "SPECTRAL_IMAGE.BSQ$")
    tif <- FALSE
    if(identical(image_path,character(0))){
      image_path <- list.files(paste0(product_path, "/"), full.names = T, recursive = T,
                               pattern = "SPECTRAL_IMAGE.TIF$")
      tif <- TRUE
    }
    
    image <- terra::rast(image_path)
    
    list_of_rasters <- lapply(1:terra::nlyr(image), function(x){return(image[[x]])})
    
    if(tif){
      extract_names <- unlist(lapply(strsplit(names(image),"_"), function(x){return(paste0("B",x[[11]]))}))
    }else{
      extract_names <- unlist(lapply(strsplit(names(image)," "), function(x){return(paste0("B",x[[2]]))}))
    }
    
    return(list(list_of_rasters,extract_names))
  }
}

#get_sat_angles ----
get_sat_angles <- function(satellite, product_path, bands_statistics, bandnames){
  if(satellite == "S2"){
    angles <- bands_statistics |>
      tidytable::select(mean) |>
      tidytable::rename(value = mean) |>
      tidytable::mutate(bands = bandnames, 
                        value = as.numeric(value)) |>
      tidytable::filter(!grep(bands, pattern = "^B.*")) |>
      tidytable::pivot_wider(names_from = bands, values_from = value)
  }
  if(satellite == "PRS"){
    read_angle_and_time <- tidytable::fread(list.files(path = product_path,
                                                       pattern = "all_angles_file.csv",
                                                       full.names = T,
                                                       recursive = T))
    
    angles <- read_angle_and_time |>
      tidytable::rename(SAA = sunaz,
                        SZA = sunzen,
                        VZA = sensor_zenith,
                        VAA = sensor_azimuth) |>
      tidytable::select(VAA,VZA,SZA,SAA)
    
    # hdf <- list.files(product_path, pattern = "*.he5$", full.names = T)
    # prova <- hdf5r::H5File$new(hdf, mode="r")
    # list_of_attributes <- hdf5r::h5attributes(prova)
    #in the list of attributes there is no "orbit type" attribute
  }
  if(satellite == "En"){
    metadata_path <- list.files(paste0(product_path, "/"), full.names = T, recursive = T,
                                pattern = "\\METADATA.XML$")
    
    data <- XML::xmlParse(metadata_path)
    
    xml_data <- XML::xmlToList(data)
    
    sunElevationAngle <- as.numeric(xml_data[["specific"]][["sunElevationAngle"]][["center"]][["text"]])
    if(sunElevationAngle < 0){
      print("Warning!. Elevation Angle less than zero. ")
    }
    sunZenithAngle <- 90-sunElevationAngle
    sunAzimithAngle <- as.numeric(xml_data[["specific"]][["sunAzimuthAngle"]][["center"]][["text"]])
    viewingZenithAngle <- as.numeric(xml_data[["specific"]][["viewingZenithAngle"]][["center"]][["text"]])
    viewingAzimithAngle <- as.numeric(xml_data[["specific"]][["viewingAzimuthAngle"]][["center"]][["text"]])
    
    angles <- data.frame(SAA = sunAzimithAngle,
                         SZA = sunZenithAngle,
                         VZA = viewingZenithAngle,
                         VAA = viewingAzimithAngle) |>
      tidytable::as_tidytable()
  }
  return(angles)
}

#get sat orbit (ascending or descending) ----
get_sat_orbit <- function(satellite, product_path){
  if(satellite == "S2"){
    json_read <- jsonlite::read_json(list.files(product_path,"*.json$",full.names = T))
    orbit_type <- json_read$properties$`sat:orbit_state`
  }else if(satellite == "En"){
    metadata_path <- list.files(paste0(product_path, "/"), full.names = T, recursive = T,
                                pattern = "\\METADATA.XML$")
    
    data <- XML::xmlParse(metadata_path)
    
    xml_data <- XML::xmlToList(data)
    
    orbit_type <- tolower(xml_data[["specific"]][["orbitDirection"]])
  }else if(satellite == "PRS"){
    # hdf <- list.files(product_path, pattern = "*.he5$", full.names = T)
    # prova <- hdf5r::H5File$new(hdf, mode="r")
    # list_of_attributes <- h5attributes(prova)
    #in the list of attributes there is no "orbit type" attribute
    orbit_type <- "descending"
  }
  
  return(orbit_type)
}

#get_statistics_dataset ----
get_statistics_dataset <- function(satellite,
                                   product_path, 
                                   polygon, 
                                   aggregation_type, 
                                   number_closest_pixels){
  
  message(product_path)
  
  
  #check if the orbit is ascending or descending for S2
  orbit_ID <- get_sat_orbit(satellite = satellite,
            product_path = product_path)
  
  bands_data <- get_sat_bands_list_and_names(satellite = satellite,
                                             product_path = product_path)
  
  date_ID <- get_sat_date(satellite = satellite,
                       product_path = product_path)
  
  time_ID <- get_sat_time(satellite = satellite,
                       product_path = product_path)
  
  sensor_ID <- get_sat_sensor_ID(satellite = satellite,
                                 product_path = product_path)
  
  bands_statistics <- lapply(bands_data[[1]], pixel_aggregation_function, polygon = polygon,
                             number_closest_pixels = number_closest_pixels, aggregation_type = aggregation_type) |>
    tidytable::bind_rows()
  
  angles <- get_sat_angles(satellite = satellite, product_path = product_path, bands_statistics = bands_statistics,
                           bandnames = bands_data[[2]])

  statistics_pivoted <- bands_statistics |> 
    tidytable::mutate(bands = bands_data[[2]]) |>
    tidytable::rename(Ref = mean) |>
    tidytable::filter(grep(bands, pattern = "^B.*")) |>
    tidytable::mutate(date = date_ID) |>
    tidytable::mutate(time = time_ID) |>
    tidytable::mutate(sensor = sensor_ID) |>
    tidytable::bind_cols(angles) |>
    tidytable::mutate(orbit_type = orbit_ID) |>
    data.table::as.data.table()
  
  return(statistics_pivoted)
}

#get_sat_data ----
get_sat_data <- function(product_paths,
                         hypstar_point_path,
                         satellite,
                         date_start,
                         date_end,
                         number_closest_pixels,
                         aggregation_type,
                         orbit_type_to_keep,
                         search_radius = 30,
                         scale){
  print(product_paths)
  
  hypstar_point <- invisible(sf::st_read(hypstar_point_path))
  
  hypstar_point_buffered <- invisible(sf::st_buffer(hypstar_point, dist = search_radius))
  
  all_datasets <- mirai::mirai_map(product_paths, function(x){return(get_statistics_dataset(satellite,x,polygon,aggregation_type,number_closest_pixels))},
                                   get_statistics_dataset = get_statistics_dataset,
                                   pixel_aggregation_function = pixel_aggregation_function,
                                   polygon = hypstar_point_buffered,
                                   aggregation_type = aggregation_type, 
                                   number_closest_pixels = number_closest_pixels, 
                                   satellite = satellite,
                                   get_sat_date = get_sat_date,
                                   get_sat_time = get_sat_time,
                                   get_sat_sensor_ID = get_sat_sensor_ID,
                                   get_sat_bands_list_and_names =get_sat_bands_list_and_names,
                                   get_sat_angles = get_sat_angles,
                                   get_sat_orbit= get_sat_orbit)[]
  
  binded <- tidytable::bind_rows(all_datasets)|>
    stats::na.omit() 
  
  if(nrow(binded) > 0){
    
    #check orbit type
    binded <- binded |>
      tidytable::filter(orbit_type %in% orbit_type_to_keep)
    
    #rescale dataset
    if(!is.na(scale)){
      binded <- binded |> 
        tidytable::mutate(Ref = Ref/scale) |>
        tidytable::mutate(sd = sd/scale)
    }
    
    #add wavelengths to the dataset
    with_wvl <- add_wvl(binded) |>
      stats::na.omit()
  }else{
    return(NULL)
  }
  
  return(with_wvl)
}

#get_s2_data ----
get_s2_data <- function(date_start, 
                        date_end,
                        repo_root_path = "//10.0.1.243/Repository/nr_products/sentinel2/l2/T32TQQ/", #masked S2 data
                        number_closest_pixels = 20,
                        search_radius = 30,
                        scale = NA, #the number to divide to
                        aggregation_type = "mean", # this can be 1,2,3 depending on: 
                        orbit_type_to_keep = c("descending"),
                        hypstar_point_path = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/VECTOR/HYPSTAR_station/Posizione_punto/JSIT_Hypstar_EPSG32632.shp",
                        output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/"){
  print(paste0("Retrieving S2 data from ", date_start, " to ", date_end))
  
  dates <- search_for_already_downloaded(date_start = date_start,
                                         date_end = date_end,
                                         output_directory = output_directory,
                                         pattern = "S2_data_from")
  
  if(!is.null(dates)){
    print("Found already extracted file")
    if(nrow(dates) > 0){
      return(dates)
    }else{
      print("No S2 acquisitions found in those range of dates")
      return(NULL)
    }
  }
  
  year_start <- lubridate::year(as.Date(date_start))
  year_end <- lubridate::year(as.Date(date_end))
  years <- as.character(year_start:year_end)
  repo_year_path <- paste0(repo_root_path, years, "/")
  
  #now you enter in the folder where there are products
  get_products_paths <- function(year_path){
    list_of_products <- list.files(year_path, full.names = T)
    list_of_dates <- as.Date(substring(basename(list_of_products),8,15),"%Y%m%d")
    return(list_of_products[list_of_dates > date_start & list_of_dates < date_end])
  }
  
  product_paths <- unlist(lapply(repo_year_path, get_products_paths))
  
  if(identical(product_paths,character(0))){
    print(paste0("non ci sono acquisizioni ", "S2", " nel periodo ", date_start, " - ", date_end))
    return(NULL)
  }
  
  sat_data <- get_sat_data(product_paths = product_paths,
                           satellite = "S2",
                           number_closest_pixels = number_closest_pixels,
                           aggregation_type = aggregation_type,
                           hypstar_point_path = hypstar_point_path,
                           orbit_type_to_keep = orbit_type_to_keep,
                           search_radius = search_radius,
                           scale = scale)
  
  if(!is.null(sat_data)){
    tidytable::fwrite(sat_data,
                      paste0(output_directory,"S2_data_from_", date_start, "_to_", date_end, ".csv"),
                      append = F)
  }else{
    print(paste0("le acquisizioni ", "S2", " nel periodo ", date_start, " - ", date_end, " sono mascherate"))
  }
  
  return(sat_data)
}


#get_PRISMA_data ----
get_PRISMA_data <- function(date_start, 
                            date_end,
                            hypstar_point_path = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/VECTOR/HYPSTAR_station/Posizione_punto/JSIT_Hypstar_EPSG32632.shp",
                            repo_root_path = "//10.0.1.243/nr_data/3_rs_data/PRISMA/JDS/processing_L1", # o //10.0.1.243/nr_data/3_rs_data/PRISMA/JDS/put_PRISMA_he5_and_S2_tif_here_L2
                            number_closest_pixels = 4,
                            search_radius = 30,
                            scale = NA, #the number to divide to
                            aggregation_type = "mean", 
                            orbit_type_to_keep = c("descending"),
                            output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/"){
  print(paste0("Retrieving PRISMA data from ", date_start, " to ", date_end))
  
  dates <- search_for_already_downloaded(date_start = date_start,
                                         date_end = date_end,
                                         output_directory = output_directory,
                                         pattern = "PRISMA_data_from")
  
  if(!is.null(dates)){
    print("Found already extracted file")
    if(nrow(dates) > 0){
      return(dates)
    }else{
      print("No PRISMA acquisitions found in those range of dates")
      return(NULL)
    }
  }
  #now you enter in the folder where there are products
  #TEMPORARY
  list_of_products <- list.dirs(path = repo_root_path,full.names = T,recursive = F)
  list_of_dates <- lapply(list_of_products,function(x){return(as.Date(substring(strsplit(basename(x), split = "_")[[1]][[5]],"1","8"), format = "%Y%m%d"))})
  product_paths <- unlist(list_of_products[list_of_dates > as.Date(date_start) & list_of_dates < as.Date(date_end)])
  
  if(identical(product_paths,character(0))){
    print(paste0("non ci sono acquisizioni ", "PRS", " nel periodo ", date_start, " - ", date_end))
    return(NULL)
  }
  
  sat_data <- get_sat_data(product_paths = product_paths,
                           satellite = "PRS",
                           number_closest_pixels = number_closest_pixels,
                           aggregation_type = aggregation_type,
                           hypstar_point_path = hypstar_point_path,
                           search_radius = search_radius,
                           orbit_type_to_keep = orbit_type_to_keep,
                           scale = scale)
  
  if(!is.null(sat_data)){
    tidytable::fwrite(sat_data,
                      paste0(output_directory,"PRISMA_data_from_", date_start, "_to_", date_end, ".csv"),
                      append = F)
  }else{
    print(paste0("le acquisizioni ", "PRS", " nel periodo ", date_start, " - ", date_end, " sono mascherate"))
  }
  
  return(sat_data)
}

#get_EnMAP_data ----
get_EnMAP_data <- function(date_start, 
                           date_end,
                           EnMAP_level_product = "L2A", #enmap level product
                           hypstar_point_path = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/VECTOR/HYPSTAR_station/Posizione_punto/JSIT_Hypstar_EPSG32632.shp", #hypstar shapefile path
                           repo_root_path = "//10.0.1.243/nr_data/3_rs_data/EnMAP/JDS/", #the main folder of EnMAP data
                           number_closest_pixels = 2,
                           search_radius = 30,
                           scale = NA,
                           aggregation_type = "mean", 
                           orbit_type_to_keep = c("descending"),
                           output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/"){
  print(paste0("Retrieving EnMAP data from ", date_start, " to ", date_end))
  
  dates <- search_for_already_downloaded(date_start = date_start,
                                         date_end = date_end,
                                         output_directory = output_directory,
                                         pattern = "EnMAP_data_from")
  
  if(!is.null(dates)){
    print("Found already extracted file")
    if(nrow(dates) > 0){
      return(dates)
    }else{
      print("No EnMAP acquisitions found in those range of dates")
      return(NULL)
    }
  }
  
  year_start <- lubridate::year(as.Date(date_start))
  year_end <- lubridate::year(as.Date(date_end))
  years <- as.character(year_start:year_end)
  repo_year_path <- paste0(repo_root_path, years, "/", EnMAP_level_product, "/")
  
  #now you enter in the folder where there are products
  get_products_paths <- function(year_path){
    list_of_products <- list.files(year_path, full.names = T)
    list_of_dates <- as.Date(substring(basename(list_of_products),30,37),"%Y%m%d")
    return(list_of_products[list_of_dates > date_start & list_of_dates < date_end])
  }
  
  product_paths <- unlist(lapply(repo_year_path, get_products_paths))
  
  if(identical(product_paths,character(0))){
    print(paste0("non ci sono acquisizioni ", "En", " nel periodo ", date_start, " - ", date_end))
    return(NULL)
  }
  
  sat_data <- get_sat_data(product_paths = product_paths,
                           satellite = "En",
                           number_closest_pixels = number_closest_pixels,
                           aggregation_type = aggregation_type,
                           hypstar_point_path = hypstar_point_path,
                           orbit_type_to_keep = orbit_type_to_keep,
                           search_radius = search_radius,
                           scale = scale)
  
  if(!is.null(sat_data)){
    tidytable::fwrite(sat_data,
                      paste0(output_directory,"EnMAP_data_from_", date_start, "_to_", date_end, ".csv"),
                      append = F)
  }else{
    print(paste0("le acquisizioni ", "En", " nel periodo ", date_start, " - ", date_end, " sono mascherate"))
  }
  
  return(sat_data)
}

#matchup_function ----
matchup_function <- function(sat_data, 
                             hypstar_data,
                             delVZA = c(""), #vector deleting View Zenith Angle inside hypstar dataset
                             delVAA = c(""), #vector deleting View Azimuth Angle inside hypstar datasets
                             
                             only_same_date = T,#only same date comparison accepted (true) or closest date (false)
                             
                             time_or_sun_angle = F, #consider time (true) or over sun azimuth and zenith angle (false) for filter
                             just_closest_time_or_sun_angle = T,#closest time/angle (true) or all times/angles in a range (false)
                             range_time_or_sun_angle = NULL,#if just_closest = F, here we need a range of hours/angles. -range/2,x,+range/2
                             
                             just_closest_view_angle = T,#closest time/angle (true) or all times/angles in a range (false)
                             #weighted_mean = F,#to execute a mean (T) or a weighted mean (F) relative to the time/angle difference
                             range_view_angle = NULL,#if just_closest = F, here we need a range of hours/angles. -range/2,x,+range/2
                             filename = NULL, #a custom name for file to save, otherwise it will be given a standard file name
                             output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/", #where to save output of matchup (and polar plot)
                             # bands_HYP = get_bands_station("HYPSTAR_JDS"), #bands of Hypstar station
                             print_polar = F, # if we want to save in the output_directory a polar plot (T) or not (F)
                             weighted_mean = F, #if we want a weighted mean (T) or a simple mean (F)
                             width_polar_plot = 10,
                             height_polar_plot = 9,
                             plot_font_size_polar_plot = 12,
                             title_font_size_polar_plot = 4.5,
                             point_size_polar_plot = 2.5,
                             maximum_rmse_polar_plot = 0.3
){
  
  #to remove specific sensor view angles
  hyp_pivot <- hypstar_data |>     
    tidytable::filter(!(VZA %in% delVZA)) |>
    tidytable::filter(!(VAA %in% delVAA))
  
  sat_sensor <- unique(substr(sat_data$sensor,1,2))
  
  if(sat_sensor == "En"){
    hypstar_resampled <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "EnMAP",
                                                        dataset_res = hyp_pivot)
  }
  if(sat_sensor == "PR"){
    hypstar_resampled <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "PRISMA",
                                                                 dataset_res = hyp_pivot)
  }
  if(sat_sensor == "S2"){
    hypstar_resampled_to_S2A <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "S2A",
                                                                 dataset_res = hyp_pivot)

    hypstar_resampled_to_S2B <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "S2B",
                                                                        dataset_res = hyp_pivot)
    
    hypstar_resampled_to_S2C <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "S2C",
                                                                        dataset_res = hyp_pivot)
    
    hypstar_resampled <- hypstar_resampled_to_S2A |> tidytable::bind_rows(hypstar_resampled_to_S2B) |>
      tidytable::bind_rows(hypstar_resampled_to_S2C)
  }
  if(!(sat_sensor %in% c("En","PR","S2"))){
    print("ERRORE")
  }
  
  bands_sat <- get_bands_sat(sat_sensor)
  
  #change col names not to confuse EnMAP B# and hypstar B#
  sat_col_renamed <- sat_data |> tidytable::rename_with(~paste0(.,"_sat"),-c(bands,date,sensor,wvl)) 
  
  hypstar_col_renamed <- hypstar_resampled |> tidytable::rename_with(~paste0(.,"_hyp"),-c(bands,date,sensor,wvl)) 
  
  if(!check_date_overlaps(sat_data = sat_col_renamed, hypstar_data = hypstar_col_renamed, only_same_date = only_same_date)){
    print("No available common dates for matchups")
    return(list(NULL,NULL))
  }
  
  #DATE PROBLEM
  date_output <- date_function(sat_col_renamed = sat_col_renamed,
                               hypstar_col_renamed = hypstar_col_renamed,
                               only_same_date = only_same_date) |>
    check_data_types()
  
  #SUN TIME OR SUN ANGLE PROBLEM
  
  time_or_sun_angle_output <- time_or_sun_angle_function(date_output = date_output,
                                                         time_or_sun_angle = time_or_sun_angle,
                                                         just_closest_time_or_sun_angle = just_closest_time_or_sun_angle,
                                                         range_time_or_sun_angle = range_time_or_sun_angle,
                                                         weighted_mean = weighted_mean)
  
  if(print_polar){
    order_time_and_date <- time_or_sun_angle_output |>
      tidytable::mutate(r = tidytable::row_number()) |>
      tidytable::group_by(date, time_hyp) |>
      tidytable::mutate(r = min(r)) 
    
    groups <- order_time_and_date |>
      tidytable::pull(r) |>
      unique()
    
    divide_by_time <- function(df,group){
      return(df |> #tidytable::mutate(operations = ":elemental:elemental:elemental:elemental")|>
               tidytable::filter(r == group))
    }
    list_of_datasets_per_time <- lapply(groups, divide_by_time, df = order_time_and_date)
    list_of_polar_plots <- lapply(list_of_datasets_per_time, plot_polar, width = width_polar_plot, height = height_polar_plot,
                                  plot_font_size = plot_font_size_polar_plot, title_font_size = title_font_size_polar_plot,
                                  point_size = point_size_polar_plot, maximum_rmse = maximum_rmse_polar_plot)
  }else{
    list_of_polar_plots = NULL
  }
  
  #VIEW ANGLE PROBLEM
  view_angle_output <- view_angle_function(time_or_sun_angle_output = time_or_sun_angle_output,
                                           range_view_angle = range_view_angle,
                                           just_closest_view_angle = just_closest_view_angle,
                                           weighted_mean = weighted_mean) |>
    tidytable::mutate(delVZA = paste(delVZA,collapse = "_")) |>
    tidytable::mutate(delVAA = paste(delVAA,collapse = "_"))
  
  #save
  if(!is.null(filename)){
    save_function(view_angle_output, filename, output_directory)
  }else{
    save_function(view_angle_output, make_title_for_csv(view_angle_output), output_directory) 
  }
  
  
  return(list(view_angle_output,list_of_polar_plots))
  
}

check_data_types <- function(date_output){
  checked_output <- date_output |>
    tidytable::mutate(date = as.Date(date)) |>
    tidytable::mutate(time_hyp = hms::as_hms(time_hyp)) |>
    tidytable::mutate(time_sat = hms::as_hms(time_sat)) |>
    tidytable::mutate(VAA_sat = as.numeric(VAA_sat)) |>
    tidytable::mutate(VZA_sat = as.numeric(VZA_sat)) |>
    tidytable::mutate(SAA_sat = as.numeric(SAA_sat)) |>
    tidytable::mutate(SZA_sat = as.numeric(SZA_sat)) |>
    tidytable::mutate(VAA_hyp = as.numeric(VAA_hyp)) |>
    tidytable::mutate(SAA_hyp = as.numeric(SAA_hyp)) |>
    tidytable::mutate(VZA_hyp = as.numeric(VZA_hyp)) |>
    tidytable::mutate(SZA_hyp = as.numeric(SZA_hyp))
}

check_date_overlaps <- function(sat_data,hypstar_data,only_same_date){
  if(only_same_date){
    list_of_sat_dates <- unique(sat_data$date)
    list_of_hyp_dates <- unique(hypstar_data$date)
    if(length(intersect(list_of_sat_dates,list_of_hyp_dates)) > 0){
      return(TRUE)
    }else{
      return(FALSE)
    }
  }else{
    return(TRUE)
  }
}

#matchup_function_best_geometry ----
matchup_function_best_geometry <- function(sat_data, 
                             hypstar_data,
                             delVZA = c(""), #vector deleting View Zenith Angle inside hypstar dataset
                             delVAA = c(""), #vector deleting View Azimuth Angle inside hypstar datasets
                             
                             only_same_date = T,#only same date comparison accepted (true) or closest date (false)
                             
                             filename = NULL, #a custom name for file to save, otherwise it will be given a standard file name
                             output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/csv/", #where to save output of matchup (and polar plot)
                             print_polar = F, # if we want to save in the output_directory a polar plot (T) or not (F)
                             width_polar_plot = 19,
                             height_polar_plot = 9,
                             plot_font_size_polar_plot = 12,
                             title_font_size_polar_plot = 4.5,
                             point_size_polar_plot = 2,
                             maximum_rmse_polar_plot = 0.3,
                             table_font_size_polar_plot = 4
){
  
  #to remove specific sensor view angles
  hyp_pivot <- hypstar_data |>     
    tidytable::filter(!(VZA %in% delVZA)) |>
    tidytable::filter(!(VAA %in% delVAA))
  
  sat_sensor <- unique(substr(sat_data$sensor,1,2))
  
  if(sat_sensor == "En"){
    hypstar_resampled <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "EnMAP",
                                                                 dataset_res = hyp_pivot)
  }
  if(sat_sensor == "PR"){
    hypstar_resampled <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "PRISMA",
                                                                 dataset_res = hyp_pivot)
  }
  if(sat_sensor == "S2"){
    hypstar_resampled_to_S2A <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "S2A",
                                                                        dataset_res = hyp_pivot)
    
    hypstar_resampled_to_S2B <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "S2B",
                                                                        dataset_res = hyp_pivot)
    
    hypstar_resampled_to_S2C <- hypstar_spectral_resampling_ref_and_std(sat_sensor = "S2C",
                                                                        dataset_res = hyp_pivot)
    
    hypstar_resampled <- hypstar_resampled_to_S2A |> tidytable::bind_rows(hypstar_resampled_to_S2B) |>
      tidytable::bind_rows(hypstar_resampled_to_S2C)
  }
  if(!(sat_sensor %in% c("En","PR","S2"))){
    print("ERRORE")
  }
  
  bands_sat <- get_bands_sat(sat_sensor)
  
  #change col names not to confuse EnMAP B# and hypstar B#
  sat_col_renamed <- sat_data |> tidytable::rename_with(~paste0(.,"_sat"),-c(bands,date,sensor,wvl)) 
  
  hypstar_col_renamed <- hypstar_resampled |> tidytable::rename_with(~paste0(.,"_hyp"),-c(bands,date,sensor,wvl)) 
  
  if(!check_date_overlaps(sat_data = sat_col_renamed, hypstar_data = hypstar_col_renamed, only_same_date = only_same_date)){
    print("No available common dates for matchups")
    return(list(NULL,NULL))
  }
  
  #DATE PROBLEM
  date_output <- date_function(sat_col_renamed = sat_col_renamed,
                               hypstar_col_renamed = hypstar_col_renamed,
                               only_same_date = only_same_date)|>
    check_data_types()
  
  #GEOMETRY PROBLEM
  geometry_output <- elemental_matchup(date_output = date_output)  |>
    tidytable::mutate(delVZA = paste(delVZA,collapse = "_")) |>
    tidytable::mutate(delVAA = paste(delVAA,collapse = "_")) 
  
  selected_geometry <- geometry_output |>
    tidytable::filter(best_geometry_3) |>  
    tidytable::select(-any_of(c("RA_diff","rel_azimuth_sat","rel_azimuth_hyp",
                                "RA_sat","RA_hyp",
                                "PI_sat","PI_hyp",
                                "PI_diff","SE_diff",
                                "SE_sat","SE_hyp","average_RA_PI_diff",
                                "average_RA_PI_SE_diff","best_geometry_1",
                                "best_geometry_2","best_geometry_3"))) 
  
  #POLAR PLOT
  if(print_polar){
    order_time_and_date <- geometry_output |>
      tidytable::mutate(r = tidytable::row_number()) |>
      tidytable::group_by(date, time_hyp) |>
      tidytable::mutate(r = min(r)) 
    
    groups <- order_time_and_date |>
      tidytable::pull(r) |>
      unique()
    
    divide_by_time <- function(df,group){
      return(df |> #tidytable::mutate(operations = ":elemental:elemental:elemental:elemental")|>
               tidytable::filter(r == group))
    }
    list_of_datasets_per_time <- lapply(groups, divide_by_time, df = order_time_and_date)
    list_of_polar_plots <- lapply(list_of_datasets_per_time, plot_polar_for_elemental, width = width_polar_plot,
                                  height = height_polar_plot,
                                  plot_font_size = plot_font_size_polar_plot,
                                  title_font_size = title_font_size_polar_plot,
                                  point_size = point_size_polar_plot,
                                  maximum_rmse = maximum_rmse_polar_plot,
                                  table_font_size = table_font_size_polar_plot)
  }else{
    list_of_polar_plots = NULL
  }
  
  #save
  if(!is.null(filename)){
    save_function(selected_geometry, filename, output_directory)
  }else{
    save_function(selected_geometry, make_title_for_csv(selected_geometry), output_directory) 
  }
  
  return(list(selected_geometry,list_of_polar_plots))
}

#elemental_matchup ----
elemental_matchup <- function(date_output){
  compute_best_config <- date_output |> 
    tidytable::mutate(rel_azimuth_sat = abs(SAA_sat-VAA_sat),
                      rel_azimuth_hyp = abs(SAA_hyp-VAA_hyp)) |>
    #using now the cosine law https://en.wikipedia.org/wiki/Law_of_cosines
    # RA_sat = acos( (cos(a*pi/180)/cos(b*pi/180) + cos(b*pi/180)/cos(a*pi/180) - tan(a*pi/180)*sin(a*pi/180)*cos(b*pi/180) - tan(b*pi/180)*sin(b*pi/180)*cos(a*pi/180) + 2*sin(a*pi/180)*sin(b*pi/180)*cos(c*pi/180) )/2) *180/pi
    # tidytable::mutate(RA_sat_v2 = acos( (cos(VZA_sat*pi/180)/cos(SZA_sat*pi/180) + cos(SZA_sat*pi/180)/cos(VZA_sat*pi/180) - tan(VZA_sat*pi/180)*sin(VZA_sat*pi/180)*cos(SZA_sat*pi/180) - tan(SZA_sat*pi/180)*sin(SZA_sat*pi/180)*cos(VZA_sat*pi/180) + 2*sin(VZA_sat*pi/180)*sin(SZA_sat*pi/180)*cos(rel_azimuth_sat*pi/180) )/2) *180/pi ) |>
    # tidytable::mutate(RA_hyp_v2 = acos( (cos(VZA_hyp*pi/180)/cos(SZA_hyp*pi/180) + cos(SZA_hyp*pi/180)/cos(VZA_hyp*pi/180) - tan(VZA_hyp*pi/180)*sin(VZA_hyp*pi/180)*cos(SZA_hyp*pi/180) - tan(SZA_hyp*pi/180)*sin(SZA_hyp*pi/180)*cos(VZA_hyp*pi/180) + 2*sin(VZA_hyp*pi/180)*sin(SZA_hyp*pi/180)*cos(rel_azimuth_hyp*pi/180) )/2) *180/pi ) |>
    tidytable::mutate(RA_sat = acos( cos(VZA_sat*pi/180) * cos(SZA_sat*pi/180) + sin(VZA_sat*pi/180) * sin(SZA_sat*pi/180) * cos(rel_azimuth_sat*pi/180) )*180/pi ) |>
    tidytable::mutate(RA_hyp = acos( cos(VZA_hyp*pi/180) * cos(SZA_hyp*pi/180) + sin(VZA_hyp*pi/180) * sin(SZA_hyp*pi/180) * cos(rel_azimuth_hyp*pi/180) )*180/pi ) |>
    #using now the dihedral angle https://en.wikipedia.org/wiki/Dihedral_angle
    # plane_inclination = acos(abs(tan(a*pi/180))/sqrt(1+tan(a*pi/180)^2+((tan(a*pi/180)-tan(b*pi/180)*cos(c*pi/180))/(tan(b*pi/180)*sin(c*pi/180)))^2))*180/pi
    tidytable::mutate(PI_sat = acos(abs((tan(SZA_sat*pi/180)-tan(VZA_sat*pi/180)*cos(rel_azimuth_sat*pi/180))/(tan(VZA_sat*pi/180)*sin(rel_azimuth_sat*pi/180)))/sqrt(1+tan(SZA_sat*pi/180)^2+((tan(SZA_sat*pi/180)-tan(VZA_sat*pi/180)*cos(rel_azimuth_sat*pi/180))/(tan(VZA_sat*pi/180)*sin(rel_azimuth_sat*pi/180)))^2))*180/pi ) |>
    tidytable::mutate(PI_hyp = acos(abs((tan(SZA_hyp*pi/180)-tan(VZA_hyp*pi/180)*cos(rel_azimuth_hyp*pi/180))/(tan(VZA_hyp*pi/180)*sin(rel_azimuth_hyp*pi/180)))/sqrt(1+tan(SZA_hyp*pi/180)^2+((tan(SZA_hyp*pi/180)-tan(VZA_hyp*pi/180)*cos(rel_azimuth_hyp*pi/180))/(tan(VZA_hyp*pi/180)*sin(rel_azimuth_hyp*pi/180)))^2))*180/pi ) |>
    #in case relative azimuth angle is zero, the configuration is redundant in plane inclination
    #for three points on a line there are infinite planes. 
    #in case the computation of PI_hyp is NA we put PI_hyp = PI_sat 
    #it is still possible for PI_sat to be NA but it is very unlikely since for satellites the angle are computed 
    #with decimal digits 
    tidytable::mutate(PI_hyp = tidytable::if_else(is.na(PI_hyp),PI_sat,PI_hyp)) |>
    tidytable::mutate(SE_sat = 90-SZA_sat) |>
    tidytable::mutate(SE_hyp = 90-SZA_hyp) |>
    tidytable::mutate(RA_diff = abs(RA_sat-RA_hyp)) |>
    tidytable::mutate(PI_diff = abs(PI_sat-PI_hyp)) |>
    tidytable::mutate(SE_diff = abs(SE_sat-SE_hyp)) |>
    tidytable::rowwise() |>
    tidytable::mutate(average_RA_PI_diff = 0.5*(RA_diff+PI_diff)) |>
    tidytable::mutate(average_RA_PI_SE_diff = (RA_diff+PI_diff+SE_diff)/3) |>
    tidytable::ungroup()
    
  filter_best_config <- compute_best_config |>
    tidytable::group_by(date) |>
    tidytable::mutate(best_geometry_1 = RA_diff == min(RA_diff)) |>
    tidytable::mutate(best_geometry_2 = average_RA_PI_diff == min(average_RA_PI_diff)) |>
    tidytable::mutate(best_geometry_3 = average_RA_PI_SE_diff == min(average_RA_PI_SE_diff)) |>
    tidytable::ungroup() |>
    tidytable::mutate(operations = ":elemental:elemental:elemental:elemental") 
  
  return(filter_best_config)
  
  #la divisione in relative_angle e plane_inclination è motivata dalla seguente considerazione
  #
  #RA_diff riguarda (principalmente) la microstruttura: 
  #in base alla geometria di diffusione della singola particella, guardare con lo stesso angolo 
  #relativo mostra lo stesso spettro di riflessione. 
  #Non è possibile escludere del tutto la macrostruttura a causa delle riflessioni multiple nel 
  #target
  #
  #plane_inclination riguarda solamente la macrostruttura:
  #cambiare piano di inclinazione mostra (fa una radiografia) della diversa macrostruttura
  #del target, ovvero di come le particelle si aggregano nel target. La singola particella infatti non 
  #può distinguere il piano di inclinazione dei raggi pertanto la microstruttura cambiando 
  #il piano di inclinazione dei raggi non può essere analizzata
  #
  #è stata aggiunta anche l'elevazione solare che sarebbe l'angolo di ingresso 
  #della luce sul target. Anche questo per un target disomogeneo influenza la
  #possibilità di riflessione
  
}


#view_mean ----
view_mean <- function(med_view_angle_output, range_view_angle, weighted_mean){
  cols <- c(operations = "")
  cols_num <- c(number_data_in_window = "")
  
  write_ops <- paste0("average_in_view_angle_window_of",range_view_angle,"_degrees")
  
  if(weighted_mean){
    write_ops <- paste0("weighted",write_ops)
  }
  
  #filter over angles (keep only angles in the selected range)
  filtered <- med_view_angle_output |>
    tidytable::filter(angle_diff < range_view_angle/2) |>
    tidytable::mutate(weight = 1/abs(angle_diff)) |>
    tidytable::select(-angle_diff) 
    
  ref_averaged <- filtered |>
    tidytable::mutate(todoweight = weighted_mean) |>
    tidytable::mutate(weight = ifelse(todoweight,weight,1)) |>
    tidytable::group_by(date,bands,wvl,sensor) |>
    tidytable::mutate(mean_Ref_hyp = weighted.mean(x = Ref_hyp, w = weight)) |>
    tidytable::select(-weight,-todoweight) |>
    #mutate(mean_std_hyp = error_propagation(std_hyp)) |>
    #mutate(mean_std_hyp = sd(Ref_hyp)) |>
    tidytable::mutate(mean_std_hyp = error_propagation_v2(std_hyp = std_hyp,
                                               sample_std_hyp = sd(Ref_hyp)))
  
  names_cols_num <- names(ref_averaged)
  
  ref_averaged <- ref_averaged |>
    tibble::add_column(!!!cols_num[!names(cols_num) %in% names_cols_num]) |>
    tidytable::mutate(number_data_in_window = paste(number_data_in_window,length(std_hyp),sep=":")) |>
    tidytable::select(-Ref_hyp,-std_hyp) |>
    tidytable::rename(Ref_hyp = mean_Ref_hyp, 
           std_hyp = mean_std_hyp)
  
  if(!weighted_mean){
    #here we do not weight the mean because we want to find a value to express the center of the sky visualized from the data 
    valid_angle <- ref_averaged |>
      tidytable::mutate(count = tidytable::row_number()) |>
      tidytable::mutate(count_max = max(count)) |>
      tidytable::select(-count) |>
      tidytable::mutate(validation_for_VZA_hyp = abs(max(VZA_hyp) - min(VZA_hyp)) > 0) |>
      tidytable::mutate(validation_for_VAA_hyp = abs(max(VAA_hyp) - min(VAA_hyp)) > 0) |> 
      tidytable::mutate(validation = validation_for_VZA_hyp & validation_for_VAA_hyp & count_max > 2) |>
      tidytable::select(-validation_for_VZA_hyp,-validation_for_VAA_hyp,-count_max)
    
    #here we have to split the computation:
    #first case: the points in the sky are 3 or more but not aligned so that 
    #they form a polygon. For those we compute the centroids
    #second case: the points in the sky are 2 or more but aligned so that they form 
    #a segment. For those we compute the midpoint. 
    
    valid_angle_T <- valid_angle |>
      tidytable::filter(validation) |>
      tidytable::ungroup() |> 
      unique()
    
    if(nrow(valid_angle_T) > 0){
      valid_angle_T <- valid_angle |>
        tidytable::filter(validation) |>
        tidytable::mutate(order = inverse_order_points(VAA_hyp,VZA_hyp)) |> 
        tidytable::arrange(order) |> 
        tidytable::select(-order) |>
        tidytable::mutate(VAA_hyp = ifelse(VAA_hyp > 180, VAA_hyp-360, VAA_hyp )) |>
        tidytable::mutate(mean_VZA_hyp = geosphere::centroid(cbind(VAA_hyp,VZA_hyp))[2]) |>
        tidytable::mutate(mean_VAA_hyp = geosphere::centroid(cbind(VAA_hyp,VZA_hyp))[1]) |>
        tidytable::mutate(mean_VAA_hyp = ifelse(mean_VAA_hyp < 0, 360 + mean_VAA_hyp, mean_VAA_hyp)) |>
        tidytable::ungroup() |>
        tidytable::select(-VZA_hyp) |>
        tidytable::select(-VAA_hyp) |>
        tidytable::rename(VZA_hyp = mean_VZA_hyp) |>
        tidytable::rename(VAA_hyp = mean_VAA_hyp) |>
        unique() 
    }
    
    valid_angle_F <- valid_angle |>
      tidytable::filter(!validation) |>
      tidytable::ungroup() |> 
      unique()
    
    if(nrow(valid_angle_F) > 0){
      valid_angle_F <- valid_angle |>
        tidytable::filter(!validation) |>
        tidytable::mutate(VAA_hyp = ifelse(VAA_hyp > 180, VAA_hyp-360, VAA_hyp )) |>
        tidytable::arrange(VAA_hyp,VZA_hyp) |>
        tidytable::mutate(mean_VZA_hyp = geosphere::midPoint(cbind(VAA_hyp,VZA_hyp)[1,],cbind(VAA_hyp,VZA_hyp)[length(VAA_hyp),])[2]) |>
        tidytable::mutate(mean_VAA_hyp = geosphere::midPoint(cbind(VAA_hyp,VZA_hyp)[1,],cbind(VAA_hyp,VZA_hyp)[length(VAA_hyp),])[1]) |>
        tidytable::mutate(mean_VAA_hyp = ifelse(mean_VAA_hyp < 0, 360 + mean_VAA_hyp, mean_VAA_hyp)) |>
        tidytable::ungroup() |>
        tidytable::select(-VZA_hyp) |>
        tidytable::select(-VAA_hyp)|>
        tidytable::rename(VZA_hyp = mean_VZA_hyp) |>
        tidytable::rename(VAA_hyp = mean_VAA_hyp) |>
        unique() 
    }
    
    view_angle_output <- valid_angle_T |> tidytable::bind_rows(valid_angle_F) |>
      tidytable::select(-validation)
    
    names_cols <- names(view_angle_output)
    
    view_angle_output <- view_angle_output |>
      tibble::add_column(!!!cols[!names(cols) %in% names_cols]) |>
      tidytable::mutate(operations = paste(operations,write_ops,sep=":") )
    
  }else{
    #as requested from GC when we do the weighted mean the viewing angle geometry recorded is the one
    #of the satellite
    
    names_cols <- names(ref_averaged)
    
    view_angle_output <- ref_averaged |>
      tibble::add_column(!!!cols[!names(cols) %in% names_cols]) |>
      tidytable::mutate(operations = paste(operations,write_ops,sep=":") ) |> 
      tidytable::mutate(VAA_hyp = VAA_sat) |>
      tidytable::mutate(VZA_hyp = VZA_sat) |>
      tidytable::ungroup() |>
      unique()
  }
  
  
  return(view_angle_output)
}

#view_closest ----
view_closest <- function(med_view_angle_output){
  
  cols <- c(operations = "")
  
  write_ops <- "closest_view_angle"
  
  closest_output <- med_view_angle_output |> 
    tidytable::group_by(date,bands,wvl,sensor) |>
    tidytable::mutate(lowest_angle_diff = min(angle_diff)) |>
    tidytable::ungroup() |>
    tidytable::filter(angle_diff == lowest_angle_diff) |>
    tidytable::select(-angle_diff,-lowest_angle_diff) 
  
  names_cols <- names(closest_output)
  
  closest_output_check <- closest_output |>
    tibble::add_column(!!!cols[!names(cols) %in% names_cols]) |>
    tidytable::mutate(operations = paste(operations,write_ops,sep=":") ) 
  
  return(closest_output_check)
}

#time_or_sun_closest ----
time_or_sun_closest <- function(med_output, time_or_angle_diff){
  
  cols <- c(operations = "")
  
  if(time_or_angle_diff){
    write_ops <- "closest_time"
    closest_output <- med_output |> 
      tidytable::group_by(date,bands,sensor,wvl) |>
      tidytable::mutate(lowest_time_diff = min(time_diff)) |>
      tidytable::ungroup() |>
      tidytable::filter(time_diff == lowest_time_diff) |>
      tidytable::select(-time_diff,-lowest_time_diff) 
  }else{
    write_ops <- "closest_sun_angle"
    closest_output <- med_output |> 
      tidytable::group_by(date,bands,wvl,sensor) |>
      tidytable::mutate(lowest_angle_diff = min(angle_diff)) |>
      tidytable::ungroup() |>
      tidytable::filter(angle_diff == lowest_angle_diff) |>
      tidytable::select(-angle_diff,-lowest_angle_diff) 
  }
  
  closest_output_check <- closest_output |>
    #qui c'è il problema che scegliendo l'orario più vicino ci possono essere due sun angles differenti che ci portiamo dietro 
    tidytable::group_by(date,sensor,bands,wvl) |> 
    tidytable::mutate(SZA_hyp = mean(SZA_hyp)) |> 
    tidytable::mutate(SAA_hyp = mean(SAA_hyp)) |>
    tidytable::ungroup() |>
    unique() 
  
  names_cols <- names(closest_output_check)
  
  closest_output_check <- closest_output_check |>
    tibble::add_column(!!!cols[!names(cols) %in% names_cols]) |>
    tidytable::mutate(operations = paste(operations,write_ops,sep=":") ) 
  
  return(closest_output_check)
}

#time_or_sun_mean ----
time_or_sun_mean <- function(med_output, range_time_or_sun_angle, time_or_sun_angle, weighted_mean){
  
  cols <- c(operations = "")
  cols_num <- c(number_data_in_window = "")
  
  #filter over time/angle (keep only times/angles in the range)
  if(time_or_sun_angle){
    write_ops <- paste0("average_in_time_window_of_",range_time_or_sun_angle,"_hours")
    filtered <- med_output |>
      tidytable::filter(time_diff < range_time_or_sun_angle/2*3600) |>
      tidytable::mutate(weight = 1/as.numeric(abs(time_diff))) |>
      tidytable::select(-time_diff) 
  }else{
    write_ops <- paste0("average_in_sun_angle_window_of",range_time_or_sun_angle,"_degrees")
    filtered <- med_output |>
      tidytable::filter(angle_diff < range_time_or_sun_angle/2) |>
      tidytable::mutate(weight = 1/as.numeric(abs(angle_diff))) |>
      tidytable::select(-angle_diff)
  }
  
  if(weighted_mean){
    write_ops <- paste0("weighted",write_ops)
  }
  
  ref_averaged <- filtered |>
    tidytable::mutate(todoweight = weighted_mean) |>
    tidytable::mutate(weight = ifelse(todoweight,weight,1)) |>
    tidytable::group_by(date,bands,sensor,wvl,VZA_hyp,VAA_hyp) |>
    tidytable::mutate(mean_Ref_hyp = weighted.mean(x = Ref_hyp, w = weight)) |>
    tidytable::select(-weight,-todoweight) |>
    #mutate(mean_std_hyp = error_propagation(std_hyp)) |>
    #mutate(mean_std_hyp = sd(Ref_hyp)) |>
    tidytable::mutate(mean_std_hyp = error_propagation_v2(std_hyp = std_hyp,
                                               sample_std_hyp = sd(Ref_hyp)))
  
  names_cols_num <- names(ref_averaged)
  
  ref_averaged <- ref_averaged |>
    tibble::add_column(!!!cols_num[!names(cols_num) %in% names_cols_num]) |>
    tidytable::mutate(number_data_in_window = paste(number_data_in_window,length(std_hyp),sep=":")) |>
    tidytable::select(-Ref_hyp,-std_hyp) |>
    tidytable::rename(Ref_hyp = mean_Ref_hyp, 
           std_hyp = mean_std_hyp) |>
    tidytable::mutate(time_hyp = mean(time_hyp))
  
  if(!weighted_mean){
    #here we do not weight the mean because we want to find a value to express the center of the sky visualized from the data 
    valid_angle <- ref_averaged |>
      tidytable::mutate(count = tidytable::row_number()) |>
      tidytable::mutate(count_max = max(count)) |>
      tidytable::select(-count) |>
      tidytable::mutate(validation_for_SZA_hyp = abs(max(SZA_hyp) - min(SZA_hyp)) > 0) |>
      tidytable::mutate(validation_for_SAA_hyp = abs(max(SAA_hyp) - min(SAA_hyp)) > 0) |> 
      tidytable::mutate(validation = validation_for_SZA_hyp & validation_for_SAA_hyp & count_max > 2) |>
      tidytable::select(-validation_for_SZA_hyp,-validation_for_SAA_hyp,-count_max) 
    
    #here we have to split the computation:
    #first case: the points in the sky are 3 or more but not aligned so that 
    #they form a polygon. For those we compute the centroids
    #second case: the points in the sky are 2 or more but aligned so that they form 
    #a segment. For those we compute the midpoint. 
    
    valid_angle_T <- valid_angle |>
      tidytable::filter(validation) |> 
      tidytable::ungroup() |> 
      unique()
    
    if(nrow(valid_angle_T)>0){
      valid_angle_T <- valid_angle |>
        tidytable::filter(validation) |>
        tidytable::mutate(order = inverse_order_points(SAA_hyp,SZA_hyp)) |>
        tidytable::arrange(order) |> 
        tidytable::select(-order) |>
        tidytable::mutate(SAA_hyp = ifelse(SAA_hyp > 180, SAA_hyp-360, SAA_hyp )) |>
        tidytable::mutate(mean_SZA_hyp = geosphere::centroid(cbind(SAA_hyp,SZA_hyp))[2]) |>
        tidytable::mutate(mean_SAA_hyp = geosphere::centroid(cbind(SAA_hyp,SZA_hyp))[1]) |>
        tidytable::mutate(mean_SAA_hyp = ifelse(mean_SAA_hyp < 0, 360 + mean_SAA_hyp, mean_SAA_hyp)) |>
        tidytable::ungroup() |>
        tidytable::select(-SZA_hyp) |>
        tidytable::select(-SAA_hyp) |>
        tidytable::rename(SZA_hyp = mean_SZA_hyp) |>
        tidytable::rename(SAA_hyp = mean_SAA_hyp) |>
        unique() 
    }
    
    valid_angle_F <- valid_angle |>
      tidytable::filter(!validation) |> 
      tidytable::ungroup() |> 
      unique()
    
    if(nrow(valid_angle_F)>0){
      valid_angle_F <- valid_angle |>
        tidytable::filter(!validation) |>
        tidytable::mutate(SAA_hyp = ifelse(SAA_hyp > 180, SAA_hyp-360, SAA_hyp )) |>
        tidytable::arrange(SAA_hyp,SZA_hyp) |>
        tidytable::mutate(mean_SZA_hyp = geosphere::midPoint(cbind(SAA_hyp,SZA_hyp)[1,],cbind(SAA_hyp,SZA_hyp)[length(SAA_hyp),])[2]) |>
        tidytable::mutate(mean_SAA_hyp = geosphere::midPoint(cbind(SAA_hyp,SZA_hyp)[1,],cbind(SAA_hyp,SZA_hyp)[length(SAA_hyp),])[1]) |>
        tidytable::mutate(mean_SAA_hyp = ifelse(mean_SAA_hyp < 0, 360 + mean_SAA_hyp, mean_SAA_hyp)) |>
        tidytable::ungroup() |>
        tidytable::select(-SZA_hyp) |>
        tidytable::select(-SAA_hyp) |>
        tidytable::rename(SZA_hyp = mean_SZA_hyp) |>
        tidytable::rename(SAA_hyp = mean_SAA_hyp) |>
        unique() 
    }
    
    time_or_sun_angle_output <- valid_angle_T |> tidytable::bind_rows(valid_angle_F) |>
      tidytable::select(-validation)
      
    names_cols <- names(time_or_sun_angle_output)
    
    #while different VZA and VAA are taken the sun position changes so its SAA and 
    #SZA change. This means that creating averages grouping by VZA and VAA 
    #will have different centroids in SAA and SZA. For this reason there will
    #be slightly different SZA and SAA for each combination of VZA and VAA.
    #To take a uniform value for all of them we average over all of them
    
    time_or_sun_angle_output <- time_or_sun_angle_output |>
      tibble::add_column(!!!cols[!names(cols) %in% names_cols]) |>
      tidytable::mutate(operations = paste(operations,write_ops,sep=":") ) |> 
      tidytable::group_by(date,sensor,wvl,bands) |>
      tidytable::mutate(SAA_hyp = mean(SAA_hyp)) |>
      tidytable::mutate(SZA_hyp = mean(SZA_hyp)) |>
      tidytable::ungroup() |>
      unique()
    
  }else{
    #as requested from GC when we do the weighted mean the viewing angle geometry recorded is the one
    #of the satellite
    
    names_cols <- names(ref_averaged)
    
    time_or_sun_angle_output <- ref_averaged |>
      tibble::add_column(!!!cols[!names(cols) %in% names_cols]) |>
      tidytable::mutate(operations = paste(operations,write_ops,sep=":") ) |> 
      tidytable::mutate(SZA_hyp = SZA_sat) |>
      tidytable::mutate(SAA_hyp = SAA_sat) |>
      tidytable::ungroup() |>
      unique()
  }
  
  return(time_or_sun_angle_output)
}

#date_function ----
date_function <- function(sat_col_renamed, hypstar_col_renamed, only_same_date){
  if(only_same_date){
    #only_same_date
    date_output <- sat_col_renamed |> tidytable::left_join(hypstar_col_renamed, by = c("bands","date","sensor","wvl")) |>
      stats::na.omit()
    
  }else{
    #closest date 
    get_name <- unique(sat_col_renamed$sensor)
    print(paste0("closest date will have the ",get_name," date as 'date' variable"))
    sat_with_date <- sat_col_renamed |> tidytable::rename(date_sat = date)
    hypstar_with_date <- hypstar_col_renamed |> tidytable::rename(date_hyp = date)
    date_output <- sat_with_date |> tidytable::left_join(hypstar_with_date, by = c("bands","sensor","wvl")) |>
      tidytable::mutate(date_diff = abs(difftime(date_sat, date_hyp))) |>
      tidytable::group_by(sensor,bands) |>
      tidytable::mutate(lowest_date_diff = min(date_diff)) |>
      tidytable::ungroup() |>
      tidytable::filter(date_diff == lowest_date_diff) |>
      tidytable::select(-date_diff,-lowest_date_diff) |>
      tidytable::select(-date_hyp) |>
      tidytable::rename(date = date_sat) |>
      stats::na.omit()
  }
  
  return(date_output)
}

#time_or_sun_angle_function ----
time_or_sun_angle_function <- function(date_output,time_or_sun_angle,just_closest_time_or_sun_angle, range_time_or_sun_angle, weighted_mean){
  cols <- c(operations = "")
  
  if(time_or_sun_angle){
    
    #create time variables and time difference
    time_output <- date_output |>
      tidytable::mutate(time_diff = abs(difftime(time_sat, time_hyp, units = "sec")))
    
    if(just_closest_time_or_sun_angle){
      #only closest time
      time_or_sun_angle_output <- time_or_sun_closest(med_output = time_output, 
                                                      time_or_angle_diff = T) 
    }else{
      #take a window of times and mean
      time_or_sun_angle_output <- time_or_sun_mean(med_output = time_output,
                                                   range_time_or_sun_angle = range_time_or_sun_angle,
                                                   time_or_sun_angle = time_or_sun_angle,
                                                   weighted_mean = weighted_mean) 
    }
  }else{
    #create time variables and angle difference
    sun_angle_output <- date_output |>
      tidytable::mutate(angle_diff = 180/pi*acos( sin(SAA_sat*pi/180)*sin(SAA_hyp*pi/180) + cos(SAA_sat*pi/180) * cos(SAA_hyp*pi/180) * cos( SZA_sat*pi/180-SZA_hyp*pi/180 ))) 
    #https://en.wikipedia.org/wiki/Great-circle_distance#cite_ref-2
    
    if(just_closest_time_or_sun_angle){
      #only closest angle
      time_or_sun_angle_output <- time_or_sun_closest(med_output = sun_angle_output, 
                                                      time_or_angle_diff = F) 
    }else{
      #take a window of angles and mean
      time_or_sun_angle_output <- time_or_sun_mean(med_output = sun_angle_output,
                                                   range_time_or_sun_angle = range_time_or_sun_angle,
                                                   time_or_sun_angle = time_or_sun_angle,
                                                   weighted_mean = weighted_mean) 
    }
  }
  return(time_or_sun_angle_output)
}

#view_angle_function ----
view_angle_function <- function(time_or_sun_angle_output, just_closest_view_angle, range_view_angle, weighted_mean){
  med_view_angle_output <- time_or_sun_angle_output |>
    tidytable::mutate(angle_diff = 180/pi*acos( sin(VAA_sat*pi/180)*sin(VAA_hyp*pi/180) + cos(VAA_sat*pi/180) * cos(VAA_hyp*pi/180) * cos( VZA_sat*pi/180-VZA_hyp*pi/180 ))) 
  #https://en.wikipedia.org/wiki/Great-circle_distance#cite_ref-2
  
  if(just_closest_view_angle){
    #only closest angle
    view_angle_output <- view_closest(med_view_angle_output = med_view_angle_output)
    
  }else{
    #take a window of angles and mean
    
    view_angle_output <- view_mean(med_view_angle_output = med_view_angle_output, 
                                   range_view_angle = range_view_angle,
                                   weighted_mean = weighted_mean)
    
  }
  return(view_angle_output)
}

#add_wvl ----
add_wvl <- function(df){
  # library(tidytable)
  
  sat_name <- unique(substr(df$sensor,1,2))
  
  sat_bands <- get_bands_sat(sat_name)
  
  res <- tidytable::left_join(df,sat_bands) |> tidytable::filter(!is.na(Ref))
  
  return(res)
}

#pivoting_longer_function ----
pivoting_longer_function <- function(df, bands){
  res2_long <- tidyr::pivot_longer(df, cols = contains("B"),
                                     names_to = "bands",
                                     values_to = "Ref",
                                     values_drop_na = TRUE) 
  res2_long <- tidytable::left_join(res2_long,bands) |> tidytable::filter(!is.na(Ref)) #not to use na.omit() that could be dangerous
  
  return(res2_long)
}

#pivoting_wider_function ----
pivoting_wider_function <- function(output_pivoted, df, unpivoted_with_bands){
  # library(tidytable)
  
  if(!output_pivoted){
    if(unpivoted_with_bands){
      not_pivoted <- df |> tidytable::select(-wvl) |>
        tidyr::pivot_wider(names_from = "bands", values_from = "Ref")
    }else{
      not_pivoted <- df |> tidytable::select(-bands) |>
        tidyr::pivot_wider(names_from = "wvl", values_from = "Ref")
    }
    
  }else{
    not_pivoted <- df
  }
  
  return(not_pivoted)
}

#get_bands_sat ----
get_bands_sat <- function(sat_name){
  if(sat_name == "PR"){
    bands_csv <- read.csv("//10.0.1.243/nr_working/emanuele/Progetto_JSIT/bands_wavelenght/PRISMA_bands.csv")
  }
  if(sat_name == "En"){
    bands_csv <- read.csv("//10.0.1.243/nr_working/emanuele/Progetto_JSIT/bands_wavelenght/EnMAP_bands.csv")
  }
  if(sat_name == "S2"){
    bands_csv <- read.csv("//10.0.1.243/nr_working/emanuele/Progetto_JSIT/bands_wavelenght/s2_bands.csv")
  }
  if(!(sat_name %in% c("S2","PR","En"))){
    bands_csv <- NULL
  }
  return(bands_csv)
}

#get_bands_station ----
get_bands_station <- function(station_name){
  if(station_name == "HYPSTAR_JDS"){
    bands_csv <- read.csv("//10.0.1.243/projects/2023_HyperNet-POP/6-script/bands_HYP.csv")
  }else{
    bands_csv <- NULL
  }
  return(bands_csv)
}

#plot_ribbon ----
plot_ribbon <- function(matchup_result,
                         color_station = "darkgreen",
                         color_sat_EnMAP = "blue",
                         color_sat_PRISMA = "orange",
                         color_sat_S2 = "red",
                         alpha = .3,
                        output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/plots/",
                        filename = NULL,
                        ylimits = c(0,0.75),
                        xlimits = c(300,1700),
                        height = 9, 
                        width = 10, 
                        plot_font_size = 14, 
                        title_font_size = 3.5,
                        point_size = 1,
                        line_size = 1){
  # library(ggplot2)
  
  sat_name <- unique(substr(matchup_result$sensor,1,2))
  
  if(sat_name == "PR"){
    sat_color <- color_sat_PRISMA
  }
  if(sat_name == "En"){
    sat_color <- color_sat_EnMAP
  }
  if(sat_name == "S2"){
    sat_color <- color_sat_S2
  }
  
  plot_function <- function(date_sel, ylimits, xlimits, matchup_result, output_directory, filename, sat_color, alpha,color_station){
    data_plot <- matchup_result |> tidytable::filter(date == date_sel) 
    title <- make_title_for_matchup_plots(data_plot)
    number_of_bands <- length(unique(matchup_result$band))
    if(number_of_bands > 50){
      plot <- ggplot(data = data_plot) + 
        geom_line(aes(x = wvl, y = Ref_sat), linewidth = line_size, color = sat_color) +
        geom_line(aes(x = wvl, y = Ref_hyp), linewidth = line_size, color = color_station) +
        geom_ribbon(aes(x = wvl, y = Ref_sat, ymin = Ref_sat - sd_sat, ymax = Ref_sat + sd_sat), alpha = alpha, fill = sat_color) +
        geom_ribbon(aes(x = wvl, y = Ref_hyp, ymin = Ref_hyp - std_hyp, ymax = Ref_hyp + std_hyp), alpha = alpha, fill = color_station) +
        ggtitle(title) +
        ylab("R [-]") +
        # ylim(0,0.6)+#limits for what we saw in the fields
        # xlim(300,1700)+#limits for hypstar range
        xlab("Wavelength [nm]") +
        theme_classic(base_size = plot_font_size) +
        theme(plot.title = element_text(size=title_font_size))
    }else{
      plot <- ggplot(data = data_plot) + 
        geom_point(aes(x = wvl, y = Ref_sat), linewidth = point_size, color = sat_color) +
        geom_point(aes(x = wvl, y = Ref_hyp), linewidth = point_size, color = color_station) +
        geom_errorbar(aes(x = wvl, y = Ref_sat, ymin = Ref_sat - sd_sat, ymax = Ref_sat + sd_sat), alpha = alpha, color = sat_color) +
        geom_errorbar(aes(x = wvl, y = Ref_hyp, ymin = Ref_hyp - std_hyp, ymax = Ref_hyp + std_hyp), alpha = alpha, color = color_station) +
        ggtitle(title) +
        ylab("R [-]") +
        # ylim(0,0.6)+#limits for what we saw in the fields
        # xlim(300,1700)+#limits for hypstar range
        xlab("Wavelength [nm]") +
        theme_classic(base_size = plot_font_size) +
        theme(plot.title = element_text(size=title_font_size))
    }
    
    if(!is.null(ylimits)){
      plot <- plot + ylim(ylimits)
    }
    
    if(!is.null(xlimits)){
      plot <- plot + xlim(xlimits)
    }
    
    if(is.null(filename)){
      filename <- paste0("ribbon_",title)
    }
    
    save_path <- paste0(output_directory, filename,".png")
    
    ggsave(plot = plot, filename = save_path, height = height, width = width, units = "cm", dpi = 400)
    
    return(plot)
  }
  
  mirai::everywhere(
    library(ggplot2)
  )
  
  val <- mirai::mirai_map(unique(matchup_result$date),
                   function(x){return(plot_function(x,
                                                    ylimits,
                                                    xlimits,
                                                    matchup_result,
                                                    output_directory,
                                                    filename,
                                                    sat_color,
                                                    alpha,
                                                    color_station))},
                   plot_function = plot_function,
                   ylimits = ylimits,
                   xlimits = xlimits,
                   matchup_result = matchup_result,
                   output_directory = output_directory,
                   filename = filename,
                   sat_color = sat_color,
                   alpha = alpha,
                   color_station = color_station,
                   make_title_for_matchup_plots = make_title_for_matchup_plots)[]
  
  return(val)
}

#plot_rainbow ----
plot_rainbow <- function(matchup_result,
                         point_size = 3,
                         output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/plots/",
                         xlimits = c(0,0.75),
                         ylimits = c(0,0.75),
                         zlimits = c(300,1700),
                         filename = NULL,
                         height = 9, 
                         width = 10, 
                         plot_font_size = 14, 
                         title_font_size = 3.5,
                         legend_font_size = 11){
  # library(ggplot2)
  palette <- c(rev(rainbow(8)[-length(rainbow(8))]),"#bbbbbb","#777777","#444444","#000000")
  values_palette <- scales::rescale(x = c(350,400,450,500,550,600,650,700,1000,1300,1800),
                            to = c(0,1))
  sat_name <- unique(substr(matchup_result$sensor,1,2))
  
  plot_function <- function(data_sel, matchup_result, zlimits, point_size, sat_name, values_palette, palette, output_directory, filename){
    data_plot <- matchup_result |> tidytable::filter(date == data_sel) 
    title <- make_title_for_matchup_plots(data_plot)
    plot <- ggplot() +
      geom_point(data = data_plot |> tidytable::filter(tidytable::between(wvl,zlimits[1],zlimits[2])), 
                 mapping = aes(x = Ref_hyp, 
                               y = Ref_sat,
                               color = wvl), 
                 size = point_size)+
      scale_color_gradientn(colours = palette,
                            na.value = NA,
                            values = values_palette,
                            name = "wvl [nm]")+
      ggtitle(title) +
      ylab(paste0(sat_name," R [-]")) +
      geom_abline(slope = 1,
                  intercept = 0,
                  alpha = 0.4,
                  linetype = "dashed")+
      xlab("Hypstar R [-]")+
      # ylim(0,0.6) +
      # xlim(0,0.6) +
      theme_classic(base_size = plot_font_size)+
      theme(aspect.ratio = 1, plot.title = element_text(size=title_font_size), legend.position = "right",
            legend.text = element_text(size =legend_font_size), legend.title = element_text(size = legend_font_size))
    
    if(is.null(filename)){
      filename <- paste0("rainbow_",title)
    }
    
    if(!is.null(xlimits)){
      plot <- plot +
        xlim(xlimits)
    }
    
    if(!is.null(ylimits)){
      plot <- plot +
        ylim(ylimits)
    }
    
    save_path <- paste0(output_directory, filename,".png")
    
    ggsave(plot = plot, filename = save_path, height = height, width = width, units = "cm", dpi = 400)
    
    return(plot)
  }
  
  mirai::everywhere(
    library(ggplot2)
  )
  val <- mirai::mirai_map(unique(matchup_result$date),
                          function(x){return(plot_function(x, matchup_result, zlimits, point_size, sat_name, values_palette, palette, output_directory, filename))},
                          plot_function = plot_function,
                          matchup_result = matchup_result, 
                          point_size = point_size, 
                          zlimits = zlimits,
                          sat_name = sat_name, 
                          values_palette = values_palette, 
                          palette = palette,
                          output_directory = output_directory, 
                          filename = filename,
                          make_title_for_matchup_plots = make_title_for_matchup_plots)[]
  
  
  return(val)
}

#plot_relative_errors ----
plot_relative_errors <- function(matchup_result,
                                 point_size = 3,
                                 ylimits = c(-60,60),
                                 xlimits = c(300,1700),
                                 output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/plots/",
                                 filename = NULL,
                                 height = 9, 
                                 width = 10, 
                                 plot_font_size = 14, 
                                 title_font_size = 3.5, 
                                 legend_font_size = 11){
  relative_error_df <- matchup_result |> tidytable::mutate(relative_error = (Ref_sat-Ref_hyp)/ Ref_hyp *100) 
  # library(ggplot2)
  
  plot_function <- function(date_sel, point_size, output_directory, filename , relative_error_df){
    
    data_plot <- relative_error_df |> tidytable::filter(date == date_sel)
    title <- make_title_for_matchup_plots(data_plot)
    
    plot <- ggplot(data = data_plot) +
      geom_abline(slope = 0, 
                  intercept = 0,
                  linetype = "dashed") +
      ggtitle(title)+
      # ylim(-60,60)+
      # xlim(300,1700)+#limits for hypstar range
      geom_point(mapping = aes(x = wvl, y = relative_error, color = abs(relative_error)), size = point_size)+
      # scale_color_gradient2('Bias (%)',      # titolo della legenda
      #                       low = '#ef5350', mid = '#52bf90', high = '#ef5350',
      #                       midpoint = 0)+
      scale_color_gradientn(colours = c('#44ce1b', '#bbdb44', '#f2a134', '#e51f1f'),
                            values = scales::rescale(x = c(0,20,40,60),
                                                     to = c(0,1)),
                            limits = c(0,60),
                            name = "Bias (%)")+
      ylab("Bias (%)")+
      xlab("Wavelengths [nm]")+
      theme_classic(base_size = plot_font_size)+
      theme(plot.title = element_text(size=title_font_size), legend.position = "bottom",
            legend.text = element_text(size =legend_font_size), legend.title = element_text(size = legend_font_size))
    
    if(is.null(filename)){
      filename <- paste0("relative_error_",title)
    }
    
    if(!is.null(xlimits)){
      plot <- plot +
        xlim(xlimits)
    }
    
    if(!is.null(ylimits)){
      plot <- plot +
        ylim(ylimits)
    }
    
    save_path <- paste0(output_directory, filename,".png")
    
    ggsave(plot = plot, filename = save_path, height = height, width = width, units = "cm", dpi = 400)
    
    return(plot)
  }
  mirai::everywhere(
    library(ggplot2)
  )
  val <- mirai::mirai_map(unique(relative_error_df$date),
                          function(x){return(plot_function(x, point_size, output_directory, filename, relative_error_df))},
                          plot_function = plot_function,
                          make_title_for_matchup_plots = make_title_for_matchup_plots,
                          point_size = point_size, 
                          output_directory = output_directory, 
                          filename = filename, 
                          relative_error_df = relative_error_df)[]
  
  
  return(val)
}

#error_propagation ----
error_propagation <- function(std_hyp){
  length <- length(std_hyp)
  squares <- as.numeric(lapply(std_hyp,function(x){return(x^2)}))
  sum <- sum(squares)
  output <- sqrt(sum)/length
  return(output)
}

#error_propagation_v2 ----
error_propagation_v2 <- function(std_hyp, sample_std_hyp){
  length <- length(std_hyp)
  squares_with_sample_std <- as.numeric(lapply(std_hyp,function(x){return(x^2 + length*sample_std_hyp^2)})) #length riequilibra per ottenere sd quando non ho varianza sulle singole misure
  return(sqrt(sum(squares_with_sample_std))/length)
}

#hypstar_spectral_resampling_ref_and_std ----
hypstar_spectral_resampling_ref_and_std <- function(sat_sensor,
                                                    dataset_res){
  #there is any need to consider propagation here?
  
  hypstar_std <- hypstar_spectral_resampling(sat_sensor = sat_sensor,
                                             dataset_res = dataset_res |> tidytable::select(-Ref) |> tidytable::rename(Ref = std)) |> 
    tidytable::mutate(sensor = sat_sensor) |>
    tidytable::rename(std = Ref)
  
  hypstar_Ref <- hypstar_spectral_resampling(sat_sensor = sat_sensor,
                                             dataset_res = dataset_res |> tidytable::select(-std)) |>
    tidytable::mutate(sensor = sat_sensor)
  
  hypstar_output <- hypstar_Ref |> tidytable::left_join(hypstar_std)
  
  return(hypstar_output)
}

#inverse_order_points ----
inverse_order_points <- function(x,y){
  exchange <- contoureR::orderPoints(cbind(x,y)[,1], cbind(x,y)[,2])
  seq <- 1:length(x)
  inverse <- data.frame(exchange,seq) |> tidytable::arrange(exchange) |> data.table::as.data.table()
  inverse_order <- inverse$seq
  return(inverse_order)
}

#save_function ----
save_function <- function(view_angle_output, filename, output_directory){
  write.table(x = view_angle_output,
              file = paste0(output_directory, filename),
              sep = ";", 
              quote = F, 
              row.names = F, 
              append = F)
}

#plot_polar ----
plot_polar <- function(time_or_sun_angle_output,
                       output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/plots/",
                       filename = NULL,
                       plot_font_size = 12,
                       title_font_size = 4.5,
                       point_size = 2.5,
                       width = 10,
                       height = 9,
                       maximum_rmse = 0.3){
  geom_coord <- time_or_sun_angle_output |> tidytable::group_by(VZA_hyp, VAA_hyp, SAA_hyp, SZA_hyp) |>
    tidytable::filter(wvl < 1350 | wvl > 1500) |> #filter the atmospheric window
    tidytable::mutate(rmse = Metrics::rmse(Ref_hyp,Ref_sat)) |>
    tidytable::ungroup() |>
    tidytable::filter(bands == bands[[1]]) #having multiple bands is redundant after computing rmse
  
  library(ggplot2)
  plot <- ggplot() +
    geom_point(data = geom_coord, aes(x = VAA_hyp, y = VZA_hyp, color = rmse),
               size = point_size) +
    scale_color_gradientn(colours = c('#44ce1b', '#bbdb44', '#f2a134', '#e51f1f'),
                          values = scales::rescale(x = c(0,maximum_rmse/3,maximum_rmse/3*2,maximum_rmse),
                                                   to = c(0,1)),
                          limits = c(0,maximum_rmse))+
    geom_text(data = geom_coord, aes(x = SAA_sat, y = SZA_sat),
              color = "darkgrey",
              size = point_size,
              label = "☼") +
    geom_text(data = geom_coord |>
                tidytable::summarise(tidytable::across(.cols = c("SAA_hyp","SZA_hyp"),
                                                       .fns = mean)), 
              aes(x = SAA_hyp, y = SZA_hyp),
              color = "black",
              size = point_size,
              label = "☼") +
    geom_text(data = geom_coord, aes(x = VAA_sat, y = VZA_sat),
              color = "darkgrey",
              size = point_size,
              label = "X") +
    coord_radial(theta = "x", start = -pi*15/180, thetalim = c(0,330), inner.radius = 0.1,
                 r.axis.inside = T) +
    ylab("VZA [rad]") +
    xlab("VAA [rad]") +
    scale_x_continuous(
      limits = c(0, 360),
      breaks = seq(0, 330, by = 30),
      minor_breaks = NULL
    )+
    theme_classic(base_size = plot_font_size)+
    theme(plot.title = element_text(size=title_font_size))+
    ggtitle(paste0(make_title_for_polar_plots(geom_coord),"_VZA_sat_",round(unique(geom_coord$VZA_sat),0),"_VAA_sat_",round(unique(geom_coord$VAA_sat),0)))
  
  if(is.null(filename)){
    filename <- paste0("polar_plot_",make_title_for_polar_plots(geom_coord),"_VZA_sat_",round(unique(geom_coord$VZA_sat),0),"_VAA_sat_",round(unique(geom_coord$VAA_sat),0))
  }
  
  save_path <- paste0(output_directory, filename,".png")
  
  ggsave(plot = plot, filename = save_path, height = height, width = width, units = "cm", dpi = 400)
  
  return(plot)
}

#plot_polar_for_elemental ----
plot_polar_for_elemental <- function(geometry_output,
                       output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/plots/",
                       filename = NULL,
                       plot_font_size = 12,
                       title_font_size = 4.5,
                       point_size = 2,
                       width = 19,
                       height = 9,
                       table_font_size = 4,
                       maximum_rmse = 0.3){
  geom_coord <- geometry_output |> tidytable::group_by(VZA_hyp, VAA_hyp, SAA_hyp, SZA_hyp) |>
    tidytable::filter(wvl < 1350 | wvl > 1500) |> #filter the atmospheric window
    tidytable::mutate(rmse = Metrics::rmse(Ref_hyp,Ref_sat)) |>
    tidytable::ungroup() |>
    tidytable::filter(bands == bands[[1]]) |> #having multiple bands is redundant after computing rmse
    tidytable::mutate(point_number = tidytable::row_number()) 
  
  library(ggplot2)
  plot <- ggplot() +
    geom_point(data = geom_coord, aes(x = VAA_hyp, y = VZA_hyp, color = rmse),
               size = point_size) +
    geom_text(data = geom_coord, aes(x = VAA_hyp, y = VZA_hyp, label = point_number),
              size = point_size/2, hjust = 0, vjust = 0) +
    geom_text(data = geom_coord, aes(x = SAA_sat, y = SZA_sat),
              color = "darkgrey",
              size = point_size,
              label = "☼") +
    geom_text(data = geom_coord |>
                tidytable::summarise(tidytable::across(.cols = c("SAA_hyp","SZA_hyp"),
                                                       .fns = mean)), 
              aes(x = SAA_hyp, y = SZA_hyp),
              color = "black",
              size = point_size,
              label = "☼") +
    geom_text(data = geom_coord, aes(x = VAA_sat, y = VZA_sat),
              color = "darkgrey",
              size = point_size,
              label = "X") +
    coord_radial(theta = "x", start = -pi*15/180, thetalim = c(0,330), inner.radius = 0.1,
                 r.axis.inside = T) +
    ylab("VZA [rad]") +
    xlab("VAA [rad]") +
    scale_color_gradientn(colours = c('#44ce1b', '#bbdb44', '#f2a134', '#e51f1f'),
                          values = scales::rescale(x = c(0,maximum_rmse/3,maximum_rmse/3*2,maximum_rmse),
                                                   to = c(0,1)),
                          limits = c(0,maximum_rmse))+
    scale_x_continuous(
      limits = c(0, 360),
      breaks = seq(0, 330, by = 30),
      minor_breaks = NULL
    )+
    theme_classic(base_size = plot_font_size)+
    theme(plot.title = element_text(size=title_font_size))+
    ggtitle(label = paste0(make_title_for_polar_plots_elemental(geom_coord),"_VZA_sat_",round(unique(geom_coord$VZA_sat),0),"_VAA_sat_",round(unique(geom_coord$VAA_sat),0),"_RA_sat_",round(unique(geom_coord$RA_sat),0),"_plane_inc_sat_",round(unique(geom_coord$PI_sat),0)))
  
  table <- geom_coord |> tidytable::select(RA_hyp, RA_diff, 
                                           PI_hyp, PI_diff, 
                                           SE_hyp, SE_diff,
                                           average_RA_PI_diff, average_RA_PI_SE_diff,
                                           rmse) |>
    tidytable::rename(av_RA_PI_diff = average_RA_PI_diff, av_RA_PI_SE_diff = average_RA_PI_SE_diff) |>
    tidytable::mutate(tidytable::across(.cols = everything(), ~round(.x,2)))
  
  table_to_plot <- ggpubr::ggtexttable(table, theme = ggpubr::ttheme(base_size = table_font_size, padding = unit(c(table_font_size/2,table_font_size/2), "mm"))) |>
    ggpubr::table_cell_font(row = 1, column = 9, color = "#0000FF", size = table_font_size) |>
    ggpubr::table_cell_font(row = 1, column = 3, color = "#B300FF", size = table_font_size) |>
    ggpubr::table_cell_font(row = 1, column = 8, color = "brown", size = table_font_size)
    
  if(sum(geom_coord$best_geometry_1) == 1){
    plot <- plot + 
      geom_point(data = geom_coord |> tidytable::filter(best_geometry_1) |> tidytable::select(VAA_hyp,VZA_hyp) |> unique(),
                 aes(x = VAA_hyp, y = VZA_hyp),
                 color = "#B300FF",
                 size = point_size,
                 shape = 1) 
  }
  
  if(sum(geom_coord$best_geometry_2) == 1){
    plot <- plot + 
      geom_point(data = geom_coord |> tidytable::filter(best_geometry_2) |> tidytable::select(VAA_hyp,VZA_hyp) |> unique(), 
                 aes(x = VAA_hyp, y = VZA_hyp),
                 color = "brown",
                 size = point_size+2,
                 shape = 1)
  }
  
  if(sum(geom_coord$best_geometry_3) == 1){
    plot <- plot + 
      geom_point(data = geom_coord |> tidytable::filter(best_geometry_3) |> tidytable::select(VAA_hyp,VZA_hyp) |> unique(), 
                 aes(x = VAA_hyp, y = VZA_hyp),
                 color = "#0000FF",
                 size = point_size+4,
                 shape = 1)
  }
  
  if(is.null(filename)){
    filename <- paste0("polar_plot_",make_title_for_polar_plots_elemental(geom_coord),"_VZA_sat_",round(unique(geom_coord$VZA_sat),0),"_VAA_sat_",round(unique(geom_coord$VAA_sat),0))
  }
  
  #set relative width to ggpubr so that the plots are with right ratio
  comboplot <- ggpubr::ggarrange(plot,table_to_plot, widths = c(1.1,1))
  
  save_path <- paste0(output_directory, filename,".png")
  
  ggsave(plot = comboplot, filename = save_path, height = height, width = width, units = "cm", dpi = 400)
  
  return(comboplot)
}

#plot_all_view_spectra ----
plot_all_view_spectra <- function(time_or_sun_angle_output,
                                  output_directory = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/plots/",
                                  title = paste0(unique(time_or_sun_angle_output$sensor),"_vs_hypstar",unique(time_or_sun_angle_output$operations)),
                                  filename = paste0("all_view_spectra_",gsub(":","_",title))){
  
}

#make_title_for_polar_plots ----
make_title_for_polar_plots <- function(time_or_sun_angle_output){
  title = paste0("SAT-",unique(substr(time_or_sun_angle_output$sensor,1,2)),
                 "_HYP",unique(time_or_sun_angle_output$level),"-",
                 unique(substr(time_or_sun_angle_output$hyp_sensor,1,4)),
                 "_DT-", 
                 gsub("-","",unique(time_or_sun_angle_output$date)),
                 "T",
                 gsub(":","",unique(time_or_sun_angle_output$time_sat)),
                 "_TIME-or-ANGLE-",
                 strsplit(strsplit(unique(time_or_sun_angle_output$operations), ":")[[1]][[2]],"_")[[1]][[1]],
                 "_WINDOW-",
                 invisible(suppressWarnings(as.numeric(tryCatch(readr::parse_number(strsplit(unique(time_or_sun_angle_output$operations), ":")[[1]][[2]]),
                                                                error = function(e){return(NULL)})))),
                 strsplit(strsplit(unique(time_or_sun_angle_output$operations), ":")[[1]][[2]],"_")[[1]][[length(strsplit(strsplit(unique(time_or_sun_angle_output$operations), ":")[[1]][[2]],"_")[[1]])]]
  )
  return(title)
}

#make_title_for_polar_plots_elemental ----
make_title_for_polar_plots_elemental <- function(time_or_sun_angle_output){
  title = paste0("SAT-",unique(substr(time_or_sun_angle_output$sensor,1,2)),
                 "_HYP",unique(time_or_sun_angle_output$level),"-",
                 unique(substr(time_or_sun_angle_output$hyp_sensor,1,4)),
                 "_DT-", 
                 gsub("-","",unique(time_or_sun_angle_output$date)),
                 "T",
                 gsub(":","",unique(time_or_sun_angle_output$time_sat)),
                 "_HYPTIME_",
                 gsub(":","",unique(time_or_sun_angle_output$time_hyp))
  )
  return(title)
}

#make_title_for_csv ----
make_title_for_csv <- function(matchup_result){
  if(strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]][[1]] == "elemental"){
    title <- paste0(unique(substr(matchup_result$sensor,1,2)),"_matchups_",
                    "HYP",unique(matchup_result$level),
                    "_from_",min(matchup_result$date),
                    "_to_",max(matchup_result$date),
                    "_bestconfig",
                    "_delVZA_",unique(matchup_result$delVZA),
                    "_delVAA_",unique(matchup_result$delVAA),
                    ".csv")
  }else{
    title <- paste0(unique(substr(matchup_result$sensor,1,2)),"_matchups_",
                    "HYP",unique(matchup_result$level),
                    "_from_",min(matchup_result$date),
                    "_to_",max(matchup_result$date),
                    "_TIME-or-ANGLE-",
                    strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]][[1]],
                    "_WINDOW-",
                    invisible(suppressWarnings(as.numeric(tryCatch(readr::parse_number(strsplit(unique(matchup_result$operations), ":")[[1]][[2]]),
                                                                   error = function(e){return(NULL)})))),
                    strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]][[length(strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]])]],
                    "_VIEW-",
                    strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[3]],"_")[[1]][[1]],
                    "_WINDOW-",
                    invisible(suppressWarnings(as.numeric(tryCatch(readr::parse_number(strsplit(unique(matchup_result$operations), ":")[[1]][[3]]),
                                                                   error = function(e){return(NULL)})))),
                    "deg",
                    "_delVZA_",unique(matchup_result$delVZA),
                    "_delVAA_",unique(matchup_result$delVAA),
                    ".csv")
  }
  
  return(title)
}

#make_title_for_matchup_plots ----
make_title_for_matchup_plots <- function(matchup_result){
  if(strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]][[1]] == "elemental"){
    title = paste0("SAT-",unique(substr(matchup_result$sensor,1,2)),
                   "_HYP",unique(matchup_result$level),"-",
                   unique(substr(matchup_result$hyp_sensor,1,4)),
                   "_DT-", 
                   gsub("-","",unique(matchup_result$date)),
                   "T",
                   gsub(":","",unique(as.character(hms::as_hms(matchup_result$time_sat)))),
                   "_bestconfig",
                   "_HYPTIME_", gsub(":","",unique(matchup_result$time_hyp)),
                   "_HYPVZA_", unique(matchup_result$VZA_hyp),
                   "_HYPVAA_", unique(matchup_result$VAA_hyp),
                   "_delVAA_", unique(matchup_result$delVAA),
                   "_delVZA_", unique(matchup_result$delVZA)
    )
  }else{
    title = paste0("SAT-",unique(substr(matchup_result$sensor,1,2)),
                   "_HYP",unique(matchup_result$level),"-",
                   unique(substr(matchup_result$hyp_sensor,1,4)),
                   "_DT-", 
                   gsub("-","",unique(matchup_result$date)),
                   "T",
                   gsub(":","",as.character(unique(matchup_result$time_sat))),
                   "_TIME-or-ANGLE-",
                   strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]][[1]],
                   "_WINDOW-",
                   invisible(suppressWarnings(as.numeric(tryCatch(readr::parse_number(strsplit(unique(matchup_result$operations), ":")[[1]][[2]]),
                                                                  error = function(e){return(NULL)})))),
                   strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]][[length(strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[2]],"_")[[1]])]],
                   "_VIEW-",
                   strsplit(strsplit(unique(matchup_result$operations), ":")[[1]][[3]],"_")[[1]][[1]],
                   "_WINDOW-",
                   invisible(suppressWarnings(as.numeric(tryCatch(readr::parse_number(strsplit(unique(matchup_result$operations), ":")[[1]][[3]]),
                                                                  error = function(e){return(NULL)})))),
                   "deg",
                   "_delVAA_", unique(matchup_result$delVAA),
                   "_delVZA_", unique(matchup_result$delVZA)
    )
  }
  
  
  return(title)
}

#get_list_of_date_datasets ----
get_list_of_date_datasets <- function(date_to_keep, dataset, width, height){
  return(dataset |> tidytable::filter(date == date_to_keep))
}

#plot_divide_by_date ----
plot_divide_by_date <- function(fns_to_plot, dataset){
  list_of_dates = unique(dataset$date)
  
  list_of_date_datasets <- lapply(list_of_dates, get_list_of_date_datasets, dataset = dataset)
  
  lapply(list_of_date_datasets, fns_to_plot)
}

#create_summary ----
create_summary <- function(date_start,
                           date_end,
                           repo_root_path_prs,
                           output_summary_folder = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/summary/",
                           hypstar_level,
                           summary_type,
                           filename = NULL){
  #get hypstar data
  hypstar_data <- get_hypstar_data(date_start = date_start, 
                                   date_end = date_end,
                                   level = hypstar_level)
  
  #get s2 data 
  s2_data <- get_s2_data(date_start = date_start,
                         date_end = date_end)
  
  if(!is.null(s2_data) & !is.null(hypstar_data)){
    print("Start matchups with S2 data")
    if(summary_type == "bestconfig"){
      matchup_result_to_S2 <- matchup_function_best_geometry(sat_data = s2_data,
                                                                hypstar_data = hypstar_data,
                                                                delVZA = c(0),
                                                                print_polar = T,
                                                                width_polar_plot = 19,
                                                                height_polar_plot = 9,
                                                                plot_font_size_polar_plot = 18,
                                                                title_font_size_polar_plot = 12,
                                                                table_font_size_polar_plot = 10,
                                                                point_size_polar_plot = 6,
                                                                maximum_rmse_polar_plot = 0.3)
      
    }else if(summary_type == "average"){
      matchup_result_to_S2 <- matchup_function(sat_data = s2_data,
                                                  hypstar_data = hypstar_data,
                                                  time_or_sun_angle = T,
                                                  just_closest_time_or_sun_angle = T,
                                                  just_closest_view_angle = F,
                                                  range_view_angle = 360,
                                                  delVZA = c(0),
                                                  weighted_mean = F,
                                                  print_polar = T,
                                                  width_polar_plot = 10,
                                                  height_polar_plot = 9,
                                                  plot_font_size_polar_plot = 18,
                                                  title_font_size_polar_plot = 12,
                                                  point_size_polar_plot = 6,
                                                  maximum_rmse_polar_plot = 0.3)
    }else{
      stop("Wrong summary type")
    }
    
    if(is.null(matchup_result_to_S2[[1]])){
      s2_ribbon_plots <- NULL
      s2_rainbow_plots <- NULL
      s2_errors_plots <- NULL
      s2_polar_plots <- NULL
    }else{
      s2_ribbon_plots <- plot_ribbon(matchup_result_to_S2[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      s2_rainbow_plots <- plot_rainbow(matchup_result_to_S2[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      s2_errors_plots <- plot_relative_errors(matchup_result_to_S2[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      s2_polar_plots <- matchup_result_to_S2[[2]]
    }
  }else{
    s2_ribbon_plots <- NULL
    s2_rainbow_plots <- NULL
    s2_errors_plots <- NULL
    s2_polar_plots <- NULL
  }
  
  #get PRS data
  PRISMA_data <- get_PRISMA_data(date_start = date_start,
                                 date_end = date_end,
                                 repo_root_path = repo_root_path_prs)
  
  if(!is.null(PRISMA_data)  & !is.null(hypstar_data)){
    print("Start matchups with PRISMA data")
    if(summary_type == "bestconfig"){
      matchup_result_to_PRISMA <- matchup_function_best_geometry(sat_data = PRISMA_data,
                                                                    hypstar_data = hypstar_data,
                                                                    delVZA = c(0),
                                                                    print_polar = T,
                                                                    width_polar_plot = 19,
                                                                    height_polar_plot = 9,
                                                                    plot_font_size_polar_plot = 18,
                                                                    title_font_size_polar_plot = 12,
                                                                    table_font_size_polar_plot = 10,
                                                                    point_size_polar_plot = 6,
                                                                    maximum_rmse_polar_plot = 0.3)
    }else if(summary_type == "average"){
      matchup_result_to_PRISMA <- matchup_function(sat_data = PRISMA_data,
                                                  hypstar_data = hypstar_data,
                                                  time_or_sun_angle = T,
                                                  just_closest_time_or_sun_angle = T,
                                                  just_closest_view_angle = F,
                                                  range_view_angle = 360,
                                                  delVZA = c(0),
                                                  weighted_mean = F,
                                                  print_polar = T,
                                                  width_polar_plot = 10,
                                                  height_polar_plot = 9,
                                                  plot_font_size_polar_plot = 18,
                                                  title_font_size_polar_plot = 12,
                                                  point_size_polar_plot = 6,
                                                  maximum_rmse_polar_plot = 0.3)
    }else{
      stop("Wrong summary type")
    }
    
    if(is.null(matchup_result_to_PRISMA[[1]])){
      PRISMA_ribbon_plots <- NULL
      PRISMA_rainbow_plots <- NULL
      PRISMA_errors_plots <- NULL
      PRISMA_polar_plots <- NULL
    }else{
      PRISMA_ribbon_plots <- plot_ribbon(matchup_result_to_PRISMA[[1]], title_font_size = 14, line_size = 1, plot_font_size = 18)
      PRISMA_rainbow_plots <- plot_rainbow(matchup_result_to_PRISMA[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      PRISMA_errors_plots <- plot_relative_errors(matchup_result_to_PRISMA[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      PRISMA_polar_plots <- matchup_result_to_PRISMA[[2]]
    }
  }else{
    PRISMA_ribbon_plots <- NULL
    PRISMA_rainbow_plots <- NULL
    PRISMA_errors_plots <- NULL
    PRISMA_polar_plots <- NULL
  }
  
  #get EnMAP data
  EnMAP_data <- get_EnMAP_data(date_start = date_start,
                               date_end = date_end)
  
  if(!is.null(EnMAP_data)  & !is.null(hypstar_data)){
    print("Start matchups with EnMAP data")
    if(summary_type == "bestconfig"){
    matchup_result_to_EnMAP <- matchup_function_best_geometry(sat_data = EnMAP_data,
                                                      hypstar_data = hypstar_data,
                                                      delVZA = c(0),
                                                      print_polar = T,
                                                      width_polar_plot = 19,
                                                      height_polar_plot = 9,
                                                      plot_font_size_polar_plot = 18,
                                                      title_font_size_polar_plot = 12,
                                                      table_font_size_polar_plot = 10,
                                                      point_size_polar_plot = 6,
                                                      maximum_rmse_polar_plot = 0.3)
    }else if(summary_type == "average"){
      matchup_result_to_EnMAP <- matchup_function(sat_data = EnMAP_data,
                                                      hypstar_data = hypstar_data,
                                                      time_or_sun_angle = T,
                                                      just_closest_time_or_sun_angle = T,
                                                      just_closest_view_angle = F,
                                                      range_view_angle = 360,
                                                      delVZA = c(0),
                                                      weighted_mean = F,
                                                      print_polar = T,
                                                     width_polar_plot = 10,
                                                     height_polar_plot = 9,
                                                     plot_font_size_polar_plot = 18,
                                                     title_font_size_polar_plot = 12,
                                                     point_size_polar_plot = 6,
                                                     maximum_rmse_polar_plot = 0.3)
    }else{
      stop("Wrong summary type")
    }
    
    if(is.null(matchup_result_to_EnMAP[[1]])){
      EnMAP_ribbon_plots <- NULL
      EnMAP_rainbow_plots <- NULL
      EnMAP_errors_plots <- NULL
      EnMAP_polar_plots <- NULL
    }else{
      EnMAP_ribbon_plots <- plot_ribbon(matchup_result_to_EnMAP[[1]], title_font_size = 14, line_size = 1, plot_font_size = 18)
      EnMAP_rainbow_plots <- plot_rainbow(matchup_result_to_EnMAP[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      EnMAP_errors_plots <- plot_relative_errors(matchup_result_to_EnMAP[[1]], title_font_size = 14, point_size = 6, plot_font_size = 18)
      EnMAP_polar_plots <- matchup_result_to_EnMAP[[2]]
    }
    
    
  }else{
    EnMAP_ribbon_plots <- NULL
    EnMAP_rainbow_plots <- NULL
    EnMAP_errors_plots <- NULL
    EnMAP_polar_plots <- NULL
  }

  if(is.null(filename)){
    pdf_name <- paste0(output_summary_folder,
                       "HYP",hypstar_level,"_",
                       summary_type,"_",
                       date_start,"_",
                       date_end,".pdf")
  }else{
    pdf_name <- paste0(output_summary_folder,filename,".pdf")
  }
  
  var <- unlist(list(s2_polar_plots,s2_ribbon_plots, s2_rainbow_plots, s2_errors_plots,
                     PRISMA_polar_plots,PRISMA_ribbon_plots, PRISMA_rainbow_plots, PRISMA_errors_plots,
                     EnMAP_polar_plots,EnMAP_ribbon_plots,EnMAP_rainbow_plots, EnMAP_errors_plots))
    
  if(length(var) > 0){
    results_list <- list()
    font_type <- "serif"
    for (iter in 1:length(var)) {
      results_list[[iter]] <- gridify::gridify(
        var[[iter]],
        layout = gridify::pharma_layout_A4(global_gpar = grid::gpar(fontfamily = font_type))
      ) 
    }
    gridify::export_to(
      results_list,
      to = pdf_name,
      width = 22, 
      height = 11)
    
  }else{
    #creaiamo un file pdf con la scritta che non ci sono matchups
    write(paste0("No matchup in the range ", date_start, " - " , date_end),
          file = gsub("pdf","txt",pdf_name),
          append = F)
  }
}

#create_week_summary ----
create_week_summary <- function(week,
                                year,
                                repo_root_path_prs,
                                output_summary_folder = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/summary/",
                                hypstar_level,
                                summary_type){
  start_date <- as.Date(paste0(year,"-01-01")) + lubridate::weeks(week-1)
  end_date <- as.Date(paste0(year,"-01-01")) + lubridate::weeks(week) - 1
  
  create_summary(date_start = start_date,
                 date_end = end_date,
                 repo_root_path_prs = repo_root_path_prs,
                 filename = paste0(year,"w",sprintf("%02d", week),"_start_",start_date,"_end_",end_date,"_HYP",hypstar_level,"_",summary_type),
                 output_summary_folder = output_summary_folder,
                 hypstar_level = hypstar_level,
                 summary_type = summary_type)
}

#generate_all_missing_summaries ----
generate_all_missing_summaries <- function(hypstar_home_path_l2a = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/PROCESSED",
                                           hypstar_home_path_l2b = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/PROCESSED_L2B",
                                           output_summary_folder = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Results/summary/",
                                           repo_root_path_prs,
                                           hypstar_level,
                                           summary_type){
  
  if(hypstar_level == "L2A"){
    full_list <- data.table::data.table(folder_name = list.dirs(hypstar_home_path_l2a, recursive = FALSE, full.names = FALSE))|> 
      tidytable::mutate(date = as.Date(substr(folder_name, 4, 11), format = "%Y%m%d"),
                        time = substr(folder_name, 12, 20))
  }else if(hypstar_level == "L2B"){
    full_list <- data.table::data.table(folder_name = list.files(hypstar_home_path_l2b, recursive = FALSE, full.names = F, pattern = "L2B_REF")) |>
      tidytable::mutate(date = as.Date(substr(basename(folder_name),26,33),format = "%Y%m%d"),
                        time = paste0("T",substr(basename(folder_name),35,38),"00")) 
  }else{
    stop("Wrong hypstar level")
  }
  
  list_of_files_to_be <- full_list |>
    tidytable::mutate(year = lubridate::year(date),
                      week = lubridate::week(date)) |>
    tidytable::select(year,week) |>
    unique() |>
    tidytable::mutate(name = paste0(year,"w",sprintf("%02d", week))) 
  
  #remove also the current week so that we wait until it has ended before doing the week summary
  list_of_generated_summaries <- c(substring(list.files(path = output_summary_folder, pattern = paste0("HYP",hypstar_level,"_",summary_type)), 1, 7), paste0(lubridate::year(Sys.Date()),"w",lubridate::week(Sys.Date())))
  
  list_of_missing_summaries <- list_of_files_to_be |>
    tidytable::filter(!(name %in% list_of_generated_summaries)) 
  
  for(i in 1:nrow(list_of_missing_summaries)){
    create_week_summary(week = list_of_missing_summaries[i]$week,
                        year = list_of_missing_summaries[i]$year,
                        repo_root_path_prs = repo_root_path_prs,
                        output_summary_folder = output_summary_folder,
                        hypstar_level = hypstar_level,
                        summary_type = summary_type) 
  }
  
}

#create_timeline_for_hyper ----
create_timeline_for_hyper <- function(repo_root_path_prs = "//10.0.1.243/nr_data/3_rs_data/PRISMA/JDS/put_PRISMA_he5_and_S2_tif_here_L2/",
                                      repo_root_path_enm = "//10.0.1.243/nr_data/3_rs_data/EnMAP/JDS/"){
  #enmap descriptors
  years <- 2024:lubridate::year(Sys.time())
  enmap_acquisitions <- as.Date(substring(list.dirs(paste0(repo_root_path_enm,years,"/L2A"), recursive = F, full.names = F),
            30,37), format = "%Y%m%d")
  
  enmap_db <- data.frame(date = enmap_acquisitions, group = rep("EnMAP",length(enmap_acquisitions)))
  
  prisma_acquisitions <- as.Date(substring(list.dirs(repo_root_path_prs, recursive = F, full.names = F),13,20),
                                 format = "%Y%m%d")             
  
  prisma_db <- data.frame(date = prisma_acquisitions, group = rep("PRISMA",length(prisma_acquisitions)))
  
  return(prisma_db |> tidytable::bind_rows(enmap_db) |> tidytable::filter(date > "2024-01-01"))
}

#create_timeline_for_multi ----
create_timeline_for_multi <- function(repo_root_path_s2 = "//10.0.1.243/Repository/nr_products/sentinel2/l2/T32TQQ/"){
  years <- 2024:lubridate::year(Sys.time())
  s2_acquisitions <- as.Date(substring(list.dirs(paste0(repo_root_path_s2,years), recursive = F, full.names = F),
                                          8,15), format = "%Y%m%d")
  all_json <- list.files(paste0(repo_root_path_s2,years), pattern = "*.json$", recursive = T,
             full.names = T)
  
  all_read_json <- lapply(all_json,jsonlite::read_json)
  
  all_orbit_types <- lapply(all_read_json,
                            function(x){
                              date <- as.Date(x$properties$datetime)
                              sat <- substring(x$properties$`s2:product_uri`,1,3)
                              orbit <- x$properties$`sat:relative_orbit`
                              tile <- x$properties$`s2:tile_id`
                              return(data.frame(date = date,
                                                sat = sat,
                                                orbit = orbit,
                                                tile = tile))
                            }
                            ) |>
    tidytable::bind_rows()
  
  valid_acquisitions <- all_orbit_types |>
    tidytable::filter(orbit == "22") |>
    tidytable::filter(tile == "32TQQ") |>
    tidytable::rename(group = sat) |>
    tidytable::select(-c("orbit","tile")) |> #remove datastrip acquisitions duplicated
    tidytable::group_by(group, date) |>
    tidytable::filter(tidytable::row_number()==1) |>
    tidytable::ungroup()
  
  return(valid_acquisitions)
}

#create_timeline_for_hypstar ----
create_timeline_for_hypstar <- function(hypstar_home_path_l2a = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/PROCESSED",
                                        hypstar_home_path_l2b = "//10.0.1.243/projects/2023_HyperNet-POP/3-DATA/PROCESSED_L2B",
                                        level){
  if(level == "L2A"){
    full_list <- data.table::data.table(folder_name = list.dirs(hypstar_home_path_l2a, recursive = FALSE, full.names = FALSE))
    
    list_of_files_to_be <- full_list |> tidytable::mutate(date = as.Date(substr(folder_name, 4, 11), format = "%Y%m%d"),
                                                          time = substr(folder_name, 12, 20)) |>
      tidytable::pull(date) |>
      unique()
  }else if(level == "L2B"){
    list_of_files_to_be <- data.table::data.table(folder_name = list.files(hypstar_home_path_l2b, recursive = FALSE, full.names = F, pattern = "L2B_REF")) |>
      tidytable::mutate(date = as.Date(substr(basename(folder_name),26,33),format = "%Y%m%d"),
                        time = paste0("T",substr(basename(folder_name),35,38),"00")) |>
      tidytable::pull(date) |>
      unique()
  }else{
    stop("Wrong level")
  }
  
  
  hypstar_list <- tapply(list_of_files_to_be, cumsum(c(TRUE, diff(list_of_files_to_be) > 2)), range) 
  listed <- lapply(1:length(hypstar_list),function(x,hypstar_list){return(hypstar_list[[x]])},
         hypstar_list  =hypstar_list)
  hypstar_db <- lapply(listed, function(x){return(data.frame(date_start = x[[1]], date_end = x[[2]]))}) |>
    tidytable::bind_rows() |>
    tidytable::mutate(group = "HYPSTAR") |>
    tidytable::mutate(type = "clear_sky") 
  
  return(hypstar_db)
}

#create_timeline ----
create_timeline <- function(timeline_repo = "//10.0.1.243/nr_working/emanuele/Progetto_JSIT/Timelines/csv",
                            plot_size = 14){
  planning <- tidytable::fread(paste0(timeline_repo,"/field_planning.csv")) |>
    tidytable::mutate(date_start = as.Date(date_start, format = "%d/%m/%Y")) |>
    tidytable::mutate(date_end = as.Date(date_end, format = "%d/%m/%Y")) |>
    tidytable::rowwise() |>
    tidytable::mutate(tooltip = paste0(type, " from ", date_start, " to ", date_end))
  
  events <- readxl::read_excel("//10.0.1.243/projects/2023_HyperNet-POP/7-IMAGES/Quaderno di campo 4SA HYPSTAR.xlsx", 
                                              col_types = c("date", "text", "text", "text")) |>
    tidytable::rename(date = Data) |>
    tidytable::mutate(date = as.Date(date)) |>
    tidytable::mutate(date_start = as.Date(date, format = "%d/%m/%Y")) |>
    tidytable::mutate(date_end = as.Date(date, format = "%d/%m/%Y")) |>
    tidytable::select(-tidytable::any_of(c("date","clock"))) |>
    tidytable::rename(tooltip = Note)
  
  HSI_classified <- tidytable::fread(paste0(timeline_repo,"/hyperspectral_acquisitions.csv")) |>
    tidytable::mutate(date = as.Date(date, format = "%d/%m/%Y"))
  
  MSI_classified <- tidytable::fread(paste0(timeline_repo,"/multispectral_acquisitions.csv"))|>
    tidytable::mutate(date = as.Date(date, format = "%d/%m/%Y"))
  
  hyperspectral_acquisitions <- create_timeline_for_hyper() |>
    tidytable::left_join(HSI_classified) |>
    tidytable::mutate(type = tidytable::if_else(is.na(type),"unclassified",type)) |>
    tidytable::mutate(date_start = as.Date(date, format = "%d/%m/%Y")) |>
    tidytable::mutate(date_end = as.Date(date, format = "%d/%m/%Y")) |>
    tidytable::select(-tidytable::any_of(c("date","clock"))) |>
    tidytable::mutate(tooltip = paste0(group, " ", type, " acquisition on ", date_start))
  
  multispectral_acquisitions <- create_timeline_for_multi() |>
    tidytable::left_join(MSI_classified, by = c("group","date"))|>
    tidytable::mutate(type = tidytable::if_else(is.na(type),"unclassified",type)) |>
    tidytable::mutate(date_start = as.Date(date, format = "%d/%m/%Y")) |>
    tidytable::mutate(date_end = as.Date(date, format = "%d/%m/%Y")) |>
    tidytable::select(-tidytable::any_of(c("date","clock"))) |>
    tidytable::mutate(tooltip = paste0(group, " ", type, " acquisition on ", date_start))
  
  hypstar_acquisitions <- create_timeline_for_hypstar(level = "L2B") |>
    tidytable::mutate(tooltip = paste0(group, " ", type, " acquisition from ", date_start, " to ", date_end))
  
  color_and_groups <- data.frame(type = c("unclassified","scattered_clouds",
                                          "clear_sky","haze_cirrus_clouds",
                                          "cloudy","partly_cloud",NA,
                                          "harvest","tillage","sowing",
                                          "flowering","positive","negative",
                                          "wheat","cover",
                                          "soybean","treatment","lodging"),
                                 plotcolor = c("black","lightblue",
                                               "blue","lightgrey",
                                               "grey","lightblue","black",
                                               "gold","brown","green",
                                               "pink","green","red",
                                               "darkgreen","red",
                                               "darkorange","brown","violet"))
  
  binded_database <- hyperspectral_acquisitions |>
    tidytable::bind_rows(multispectral_acquisitions) |>
    tidytable::bind_rows(events)|>
    tidytable::bind_rows(planning)|>
    tidytable::bind_rows(hypstar_acquisitions) |>
    tidytable::left_join(color_and_groups, by = c("type"))
  
  plotlyplot <- vistime::vistime(data = binded_database,
                   col.event = "type",
                   col.start = "date_start",
                   col.end = "date_end",
                   col.group = "group",
                   col.color = "plotcolor",
                   col.tooltip = "tooltip",
                   linewidth = plot_size,
                   show_labels = F)
  
  return(plotlyplot)
}
