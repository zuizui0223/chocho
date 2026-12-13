#!/usr/bin/env Rscript
# Reuse verified raw mapper without changing its output. Derive temporary
# plant-level geography using identical origin validity rules for both stages.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4L)
source("scripts/map_stage_partner_quantity_20261213.R")
scope<-read.csv(file.path(inp,"plant_scope.csv"),stringsAsFactors=FALSE)
panel<-unique(scope$species[scope$type=="species"])
islands<-unique(scope$species[scope$type=="island"])
mainland<-unique(scope$species[scope$type=="mainland"])
stopifnot(length(panel)==26,length(islands)==119,length(mainland)==237,
          all(islands%in%regions),all(mainland%in%regions))
# Common origin policy for this diagnostic only: accepted species, valid
# nonconflicting native/introduced origin, extant and nondoubtful.
pids<-intersect(unique(Acur$plant_name_id),accepted)
aa<-unique(a[a$species%in%panel & a$source%in%c("eu","dopi") & a$id%in%pids,c("species","id")])
ll<-unique(l[l$species%in%panel & l$id%in%pids,c("species","id")])
aa$adult<-1L;ll$larva<-1L
p<-merge(aa,ll,by=c("species","id"),all=TRUE)
p$adult[is.na(p$adult)]<-0L;p$larva[is.na(p$larva)]<-0L
stopifnot(all(p$adult+p$larva>=1L),all(panel%in%p$species))
q<-unique(n[n$plant_name_id%in%p$id,c("plant_name_id","family")])
stopifnot(!anyDuplicated(q$plant_name_id))
p$family<-as.character(q$family[match(p$id,q$plant_name_id)])
countgeo<-function(dis,reg){
  tt<-table(dis$plant_name_id[dis$area_code_l3%in%reg])
  u<-as.integer(tt[p$id]);u[is.na(u)]<-0L;u
}
p$native_global<-countgeo(Anat,regions)
p$current_global<-countgeo(Acur,regions)
p$native_island<-countgeo(Anat,islands);p$current_island<-countgeo(Acur,islands)
p$native_mainland<-countgeo(Anat,mainland);p$current_mainland<-countgeo(Acur,mainland)
stopifnot(all(p$current_global>=p$native_global),all(p$current_island>=p$native_island),all(p$current_mainland>=p$native_mainland))
write.csv(p,file.path(inp,"temporary_plant_membership.csv"),row.names=FALSE,na="")
cat("PLANT_DIAGNOSTIC_MEMBERSHIPS=",nrow(p),"\n",sep="")
