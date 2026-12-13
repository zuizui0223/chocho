#!/usr/bin/env Rscript
# Counts of distinct documented partner plant IDs, not abundance, biomass or flowers.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4)
wc<-args[1];inp<-args[2];frozen<-args[3];out<-args[4];dir.create(out,recursive=TRUE,showWarnings=FALSE)
e<-new.env(parent=emptyenv())
load(file.path(wc,"data","wcvp_names.rda"),envir=e);load(file.path(wc,"data","wcvp_distributions.rda"),envir=e)
n<-get("wcvp_names",envir=e);d<-get("wcvp_distributions",envir=e)
clean<-function(x)trimws(ifelse(is.na(x),"",as.character(x)))
n$plant_name_id<-as.character(n$plant_name_id);n$accepted_plant_name_id<-as.character(n$accepted_plant_name_id)
rank<-tolower(clean(n$taxon_rank));status<-tolower(clean(n$taxon_status))
accepted<-unique(n$plant_name_id[rank=="species"&status=="accepted"])
q<-read.csv(file.path(frozen,"data/frozen/figure_sources/anthropogenic_species_metrics.csv"),stringsAsFactors=FALSE)
taxa<-sort(unique(q$species));stopifnot(length(taxa)==239L)
g<-read.csv("results/island-mainland-resource-q1/region_metrics.csv",stringsAsFactors=FALSE)
regions<-sort(unique(g$area_code_l3));stopifnot(length(regions)==369)
a<-read.csv(file.path(inp,"adult_edges.csv"),stringsAsFactors=FALSE)
h<-read.csv(file.path(inp,"hosts.csv"),stringsAsFactors=FALSE,check.names=FALSE,na.strings="")
stopifnot(nrow(h)==140485L)
l<-unique(data.frame(species=paste(clean(h[["Insect Genus"]]),clean(h[["Insect Species"]])),plant=paste(clean(h[["Hostplant Genus"]]),clean(h[["Hostplant Species"]]))))
l<-l[l$species %in% taxa,]
nameset<-unique(c(a$plant,l$plant))
x<-n[rank=="species"&n$taxon_name %in% nameset,];st<-tolower(clean(x$taxon_status))
missing<-is.na(x$accepted_plant_name_id)|!nzchar(x$accepted_plant_name_id)
x$accepted_plant_name_id[missing&st=="accepted"]<-x$plant_name_id[missing&st=="accepted"]
lk<-split(x$accepted_plant_name_id,x$taxon_name)
resolve<-function(s,strict){
  ids<-unique(lk[[s]]);ids<-ids[!is.na(ids)&nzchar(ids)]
  if(length(ids)==1L&&(!strict||ids %in% accepted))ids else ""
}
a$id<-vapply(a$plant,resolve,character(1),strict=TRUE);l$id<-vapply(l$plant,resolve,character(1),strict=FALSE)
a<-unique(a[a$id!="",c("source","species","id")]);l<-unique(l[l$id!="",c("species","id")])
cat("QUANTITY_LARVAL_EDGES=",nrow(l)," PLANTS=",length(unique(l$id)),"\n",sep="")
stopifnot(nrow(l)==2596,length(unique(l$id))==1706)
d$plant_name_id<-as.character(d$plant_name_id);d$area_code_l3<-as.character(d$area_code_l3)
d<-d[d$plant_name_id %in% unique(c(a$id,l$id))&d$area_code_l3 %in% regions&as.integer(d$extinct)%in%0L&as.integer(d$location_doubtful)%in%0L,]
d$introduced<-as.character(d$introduced)
# Exact original larval native and current rules; adult flags conflict quarantine.
Lcur<-unique(d[c("plant_name_id","area_code_l3")])
Lnat<-unique(d[d$introduced%in%"0",c("plant_name_id","area_code_l3")])
ad<-unique(d[d$introduced%in%c("0","1"),c("plant_name_id","area_code_l3","introduced")])
k<-paste(ad$plant_name_id,ad$area_code_l3,sep="|");bad<-unique(k[duplicated(k)|duplicated(k,fromLast=TRUE)])
ad<-ad[!k %in% bad,]
Acur<-unique(ad[c("plant_name_id","area_code_l3")]);Anat<-unique(ad[ad$introduced=="0",c("plant_name_id","area_code_l3")])
# Count distinct plant IDs. Total list denominator restricted to partner IDs with
# mapped geography in the frozen 369 regions; retain unmapped taxa as unknown.
build<-function(ed,cur,nat,mode){
  ed<-unique(ed[c("species","id")]);ed<-ed[ed$id%in%cur$plant_name_id,]
  if(!nrow(ed))stop("empty partner source ",mode)
  cnt<-function(dist){
    tmp<-merge(ed,dist,by.x="id",by.y="plant_name_id")
    if(nrow(tmp)==0)stop("empty mapping")
    as.data.frame(table(factor(tmp$species,levels=taxa),factor(tmp$area_code_l3,levels=regions)),stringsAsFactors=FALSE)
  }
  v<-cnt(cur);w<-cnt(nat);names(v)<-c("species","region","current");stopifnot(all(v$species==w$Var1),all(v$region==w$Var2))
  v$native<-w$Freq;v$introduced_increment<-v$current-v$native
  nn<-table(ed$species);v$list_size<-as.integer(nn[as.character(v$species)]);v$list_size[is.na(v$list_size)]<-0L
  stopifnot(all(v$current>=v$native),all(v$current<=v$list_size))
  v$mode<-mode;v
}
res<-list(build(l,Lcur,Lnat,"larva"))
for(src in c("eu","dopi","globi","restricted"))res[[length(res)+1]]<-build(a[a$source==src,],Acur,Anat,src)
for(src in c("eu_dopi","restricted_union","all_three")){
  group<-switch(src,eu_dopi=c("eu","dopi"),restricted_union=c("eu","dopi","restricted"),all_three=c("eu","dopi","globi"))
  res[[length(res)+1]]<-build(a[a$source%in%group,],Acur,Anat,src)
}
z<-do.call(rbind,res);stopifnot(nrow(z)==239*369*8)
write.csv(z,file.path(out,"partner_counts.csv"),row.names=FALSE)
cat("QUANTITY_COUNT_ROWS=",nrow(z),"\n",sep="")
