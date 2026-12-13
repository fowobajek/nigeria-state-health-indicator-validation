#!/usr/bin/env Rscript
# Local display geometry for the figures. Never commit the output.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L)stop("Expected the DHS 2024 boundary ZIP path and a local JSON output path")
archive <- normalizePath(args[1],mustWork=TRUE)
layers <- grep("[.]shp$",unzip(archive,list=TRUE)$Name,value=TRUE,ignore.case=TRUE)
geo <- do.call(rbind,lapply(layers,function(x)
  sf::st_read(paste0("/vsizip/",archive,"/",x),quiet=TRUE)))
geo <- geo[geo$REGVAR=="shstate",]
state <- tools::toTitleCase(tolower(trimws(geo$REGNAME)))
state[grepl('abuja|^fct',state,ignore.case=TRUE)] <- 'FCT'
stopifnot(length(state)==37L, !anyDuplicated(state), "FCT" %in% state)
geo <- sf::st_transform(sf::st_make_valid(geo),3857)
# Use EPSG:3857 only for display. Simplification does not enter the graph.
p <- sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(geo)))
gg <- sf::st_simplify(sf::st_geometry(geo),dTolerance=420,preserveTopology=TRUE)
areas <- lapply(seq_along(state),function(i) {
  crd <- sf::st_coordinates(gg[i])
  rings <- split(seq_len(nrow(crd)),interaction(as.data.frame(crd[,-(1:2),drop=FALSE]),drop=TRUE))
  list(anchor=unname(round(p[i,])),rings=unname(lapply(rings,function(j)
    unname(round(crd[j,1:2,drop=FALSE])))))
})
names(areas) <- state
jsonlite::write_json(areas,args[2],auto_unbox=TRUE,digits=12)

