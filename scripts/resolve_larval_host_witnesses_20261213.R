#!/usr/bin/env Rscript
# Exact named candidate resolution and fixed HOSTS lookup.
# Do not turn a plant mention into confirmed feeding.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
p<-args[1];wc<-args[2];hosts<-args[3];out<-args[4]
ev<-read.csv(file.path(p,"events.csv"),stringsAsFactors=FALSE)
a<-read.csv(file.path(p,"candidates.csv"),stringsAsFactors=FALSE)
e<-new.env(parent=emptyenv())
load(file.path(wc,"data","wcvp_names.rda"),envir=e)
load(file.path(wc,"data","wcvp_distributions.rda"),envir=e)
n<-get("wcvp_names",envir=e); d<-get("wcvp_distributions",envir=e)
h<-read.csv(hosts,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c(""))
stopifnot(nrow(h)==140485L)
clean<-function(x)trimws(gsub("[[:space:]]+"," ",as.character(x)))
h$butterfly<-clean(paste(h[["Insect Genus"]],h[["Insect Species"]]))
h$plant<-clean(paste(h[["Hostplant Genus"]],h[["Hostplant Species"]]))
h<-unique(h[h$butterfly %in% unique(ev$species),c("butterfly","plant")])
n$plant_name_id<-as.character(n$plant_name_id)
n$accepted_plant_name_id<-as.character(n$accepted_plant_name_id)
n$taxon_name<-as.character(n$taxon_name)
n$rank<-tolower(clean(n$taxon_rank));n$status<-tolower(clean(n$taxon_status))
accept<-n[n$rank %in% "species"&n$status %in% "accepted",]
ids<-unique(accept$plant_name_id)
nameset<-unique(c(a$plant,h$plant))
x<-n[n$rank %in% "species"&n$taxon_name %in% nameset,]
m<-is.na(x$accepted_plant_name_id)|!nzchar(x$accepted_plant_name_id)
x$accepted_plant_name_id[m & x$status %in% "accepted"]<-x$plant_name_id[m & x$status %in% "accepted"]
lk<-split(x$accepted_plant_name_id,x$taxon_name)
resolve<-function(s){
  j<-unique(lk[[s]]);j<-j[!is.na(j)&nzchar(j)]
  if(length(j)==1L&&j %in% ids)j else ""
}
map<-setNames(vapply(nameset,resolve,character(1)),nameset)
a$accepted_id<-unname(map[a$plant]);h$accepted_id<-unname(map[h$plant])
hn<-unique(paste(h$butterfly[h$accepted_id!=""],h$accepted_id[h$accepted_id!=""],sep="|"))
an<-setNames(accept$taxon_name,accept$plant_name_id)
a$accepted_plant<-unname(an[a$accepted_id])
a$known_HOSTS_pair<-paste(a$species,a$accepted_id,sep="|") %in% hn & a$accepted_id!=""
d$plant_name_id<-as.character(d$plant_name_id);d$area_code_l3<-as.character(d$area_code_l3);d$introduced<-as.character(d$introduced)
z<-unique(d[d$plant_name_id %in% unique(a$accepted_id[a$accepted_id!=""])&
  d$extinct %in% 0&d$location_doubtful %in% 0&d$introduced %in% c("0","1"),
  c("plant_name_id","area_code_l3","introduced")])
origin<-split(z$introduced,paste(z$plant_name_id,z$area_code_l3,sep="|"))
a$origin<-vapply(seq_len(nrow(a)),function(i){
  x<-unique(origin[[paste(a$accepted_id[i],a$region[i],sep="|")]])
  if(a$accepted_id[i]=="")"unresolved_name" else if(length(x)!=1L)"unresolved_origin" else if(x=="1")"introduced" else "native"
},character(1))
write.csv(a,file.path(p,"resolved_candidates.csv"),row.names=FALSE,na="")
cat("RESOLVED_PLANT_CANDIDATE_ROWS=",sum(a$accepted_id!="")," KNOWN_HOST_ROWS=",sum(a$known_HOSTS_pair),"\n",sep="")
