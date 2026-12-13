#!/usr/bin/env Rscript
source("scripts/map_stage_plant_attributes_20261213.R")
v<-unique(n[n$plant_name_id%in%p$id&rank=="species"&status=="accepted",c("plant_name_id","taxon_name")])
names(v)<-c("id","name")
stopifnot(nrow(v)==675L,!anyDuplicated(v$id),setequal(v$id,p$id))
write.csv(v,file.path(inp,"temporary_accepted_plant_names.csv"),row.names=FALSE,na="")
