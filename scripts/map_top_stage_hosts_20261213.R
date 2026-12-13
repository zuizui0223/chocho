#!/usr/bin/env Rscript
# Exact previous WCVP origin rules, restricted to the frozen top10 plant IDs.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2L)
inp<-args[1];wc<-args[2]
e<-new.env(parent=emptyenv())
load(file.path(wc,"data","wcvp_distributions.rda"),envir=e)
d<-get("wcvp_distributions",envir=e)
top<-read.csv(file.path(inp,"top_plant_ids.csv"),colClasses="character")
reg<-read.csv(file.path(inp,"regions.csv"),colClasses="character")$region
stopifnot(nrow(top)==10L,length(unique(top$id))==10L,length(reg)==119L)
d$plant_name_id<-as.character(d$plant_name_id);d$area_code_l3<-as.character(d$area_code_l3);d$introduced<-as.character(d$introduced)
z<-unique(d[d$plant_name_id%in%top$id & d$area_code_l3%in%reg & as.integer(d$extinct)%in%0L & as.integer(d$location_doubtful)%in%0L & d$introduced%in%c("0","1"),c("plant_name_id","area_code_l3","introduced")])
k<-paste(z$plant_name_id,z$area_code_l3,sep="|");bad<-unique(k[duplicated(k)|duplicated(k,fromLast=TRUE)])
z<-z[!k%in%bad,]
z$origin<-ifelse(z$introduced=="1","introduced","native")
names(z)[1:2]<-c("id","region")
write.csv(z[c("id","region","origin")],file.path(inp,"top_plant_geography.csv"),row.names=FALSE)
cat("TOP_PLANT_GEOGRAPHY_ROWS=",nrow(z),"\n",sep="")
