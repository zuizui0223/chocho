#!/usr/bin/env Rscript
# Additional source attributes on the exact fixed26 membership, not new diets.
source("scripts/map_stage_plant_identity_20261213.R")
stopifnot(nrow(p)==1246L,sum(p$adult==1L&p$larva==1L)==25L,
          sum(p$adult==1L&p$larva==0L)==753L,sum(p$adult==0L&p$larva==1L)==468L)
stopifnot(all(c("taxon_name","genus","lifeform_description","climate_description")%in%names(n)))
q<-n[n$plant_name_id%in%p$id&rank=="species"&status=="accepted",c("plant_name_id","taxon_name","genus","lifeform_description","climate_description")]
stopifnot(!anyDuplicated(q$plant_name_id),all(p$id%in%q$plant_name_id))
idx<-match(p$id,q$plant_name_id)
p$lifeform_raw<-as.character(q$lifeform_description[idx])
p$climate_raw<-as.character(q$climate_description[idx])
p$genus<-as.character(q$genus[idx])
# Resolve the original FAO exact binomials to WCVP accepted species.
fao<-read.csv(file.path(inp,"fao_taxa.csv"),stringsAsFactors=FALSE)
stopifnot(sum(fao$type=="exact")==179L,sum(fao$type=="wildcard")==42L)
crop<-fao$name[fao$type=="exact"];wild<-fao$name[fao$type=="wildcard"]
y<-n[rank=="species"&n$taxon_name%in%crop,]
ys<-tolower(clean(y$taxon_status))
miss<-is.na(y$accepted_plant_name_id)|!nzchar(y$accepted_plant_name_id)
y$accepted_plant_name_id[miss&ys=="accepted"]<-y$plant_name_id[miss&ys=="accepted"]
lkcrop<-split(as.character(y$accepted_plant_name_id),y$taxon_name)
res<-function(s){
  ids<-unique(lkcrop[[s]]);ids<-ids[!is.na(ids)&nzchar(ids)]
  if(length(ids)==1L&&ids%in%accepted)ids else ""
}
cr<-data.frame(name=crop,id=vapply(crop,res,character(1)),stringsAsFactors=FALSE)
p$listed_exact<-as.integer(p$id%in%cr$id[cr$id!=""])
p$listed_wildcard<-as.integer(p$listed_exact==1L|p$genus%in%wild)
write.csv(cr,file.path(inp,"temporary_fao_resolution.csv"),row.names=FALSE,na="")
write.csv(p,file.path(inp,"temporary_plant_attributes.csv"),row.names=FALSE,na="")
cat("PLANT_TRAIT_MEMBERSHIPS=",nrow(p)," UNIQUE_IDS=",length(unique(p$id)),
    " FAO_RESOLVED=",sum(cr$id!=""),"\n",sep="")
