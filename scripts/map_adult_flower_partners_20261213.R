#!/usr/bin/env Rscript
# Reconstruct documented European flower-visitor partner geography, not
# nectar consumption, adult abundance, complete diets or historical arrivals.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
visfile<-args[1]; wc<-args[2]; rosterfile<-args[3]; out<-args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cat("Reading exact EuPPollNet final CSV\n")
v<-read.csv(gzfile(visfile),stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
required<-c("Plant_accepted_name","Pollinator_accepted_name","Study_id")
if(!all(required %in% names(v)))stop("Actual source columns: ",paste(names(v),collapse="|"))
cat("SOURCE_ROWS=",nrow(v)," SOURCE_COLUMNS=",paste(names(v),collapse="|"),"\n",sep="")
ro<-read.csv(rosterfile,stringsAsFactors=FALSE)
ro<-ro[ro$species!="Achalarus lyciades",]
stopifnot(nrow(ro)==224L,length(unique(ro$species))==224L)
clean<-function(x) trimws(gsub("[[:space:]]+"," ",as.character(x)))
v$Plant_accepted_name<-clean(v$Plant_accepted_name)
v$Pollinator_accepted_name<-clean(v$Pollinator_accepted_name)
focal<-v[!is.na(v$Pollinator_accepted_name)&v$Pollinator_accepted_name %in% ro$species,required,drop=FALSE]
if(!nrow(focal))stop("No exact insect-binomial overlap")
binomial<-function(x) !is.na(x)&grepl("^[A-Z][A-Za-z-]+ [a-z][a-z-]+$",x)
focal_bin<-focal[binomial(focal$Plant_accepted_name),,drop=FALSE]
edges<-unique(focal_bin)
cat("FOCAL_ROWS=",nrow(focal)," FOCAL_SPECIES=",length(unique(focal$Pollinator_accepted_name))," BINOMIAL_ROWS=",nrow(focal_bin),"\n",sep="")
e<-new.env(parent=emptyenv())
load(file.path(wc,"data","wcvp_names.rda"),envir=e)
load(file.path(wc,"data","wcvp_distributions.rda"),envir=e)
n<-get("wcvp_names",envir=e); d<-get("wcvp_distributions",envir=e)
stopifnot(all(c("plant_name_id","taxon_name","taxon_rank","taxon_status","accepted_plant_name_id") %in% names(n)))
stopifnot(all(c("plant_name_id","area_code_l3","introduced","extinct","location_doubtful") %in% names(d)))
n$plant_name_id<-as.character(n$plant_name_id)
n$accepted_plant_name_id<-as.character(n$accepted_plant_name_id)
n$taxon_name<-as.character(n$taxon_name)
n$rank<-tolower(clean(n$taxon_rank));n$status<-tolower(clean(n$taxon_status))
accepted<-n[!is.na(n$rank)&n$rank=="species"&!is.na(n$status)&n$status=="accepted",]
valid_ids<-unique(accepted$plant_name_id)
exact<-n[n$rank %in% "species" & n$taxon_name %in% unique(edges$Plant_accepted_name),]
missing_id<-is.na(exact$accepted_plant_name_id)|!nzchar(exact$accepted_plant_name_id)
exact$accepted_plant_name_id[missing_id & exact$status %in% "accepted"]<-exact$plant_name_id[missing_id & exact$status %in% "accepted"]
lookup<-split(exact$accepted_plant_name_id,exact$taxon_name)
plants<-sort(unique(edges$Plant_accepted_name))
resolve<-function(p){
  ids<-unique(lookup[[p]])
  ids<-ids[!is.na(ids)&nzchar(ids)]
  ok<-length(ids)==1L && ids %in% valid_ids
  data.frame(plant=p,accepted_id=if(ok) ids[[1]] else "",status=if(ok) "resolved" else if(!length(ids)) "unmatched" else "ambiguous_or_not_accepted_species",stringsAsFactors=FALSE)
}
cross<-do.call(rbind,lapply(plants,resolve))
a<-merge(edges,cross[cross$status=="resolved",],by.x="Plant_accepted_name",by.y="plant")
d$plant_name_id<-as.character(d$plant_name_id)
d$area_code_l3<-as.character(d$area_code_l3)
d$introduced<-as.character(d$introduced)
z<-unique(d[d$plant_name_id %in% a$accepted_id & !is.na(d$area_code_l3) & nzchar(d$area_code_l3)&
  as.character(d$extinct) %in% "0" & as.character(d$location_doubtful) %in% "0" & d$introduced %in% c("0","1"),
  c("plant_name_id","area_code_l3","introduced")])
# Quarantine conflicting origin for a plant-region; do not choose one origin.
kr<-paste(z$plant_name_id,z$area_code_l3,sep="|")
bad<-unique(kr[duplicated(kr)|duplicated(kr,fromLast=TRUE)])
z<-z[!kr %in% bad,]
a<-a[a$accepted_id %in% z$plant_name_id,]
a<-unique(a)
b<-split(z,z$plant_name_id)
stats<-list(); cells<-list()
for(s in sort(ro$species)){
  q<-a[a$Pollinator_accepted_name==s,]
  ids<-sort(unique(q$accepted_id))
  studies<-unique(as.character(q$Study_id[!is.na(q$Study_id)&nzchar(as.character(q$Study_id))]))
  nrows<-nrow(focal[focal$Pollinator_accepted_name==s,])
  ng<-unique(focal_bin$Plant_accepted_name[focal_bin$Pollinator_accepted_name==s])
  native<-character();intro<-character()
  for(id in ids){
    x<-b[[id]]
    native<-union(native,x$area_code_l3[x$introduced=="0"])
    intro<-union(intro,x$area_code_l3[x$introduced=="1"])
  }
  cur<-union(native,intro)
  stats[[length(stats)+1L]]<-data.frame(species=s,flower_visitor_rows=nrows,
       named_flower_plant_species=length(ng),resolved_distributed_plant_species=length(ids),
       resolved_source_studies=length(studies),native_regions=length(native),
       current_regions=length(cur),added_regions=length(setdiff(cur,native)))
  if(length(cur)){
    cells[[length(cells)+1L]]<-data.frame(species=s,region=sort(cur),
       adult_native=as.integer(sort(cur)%in%native),adult_current=1L)
  }
}
stats<-do.call(rbind,stats)
cells<-if(length(cells))do.call(rbind,cells) else data.frame(species=character(),region=character(),adult_native=integer(),adult_current=integer())
stopifnot(nrow(stats)==224L,all(stats$current_regions>=stats$native_regions))
write.csv(stats,file.path(out,"adult_partner_species_summary.csv"),row.names=FALSE)
write.csv(cells,file.path(out,"adult_partner_resource_cells.csv"),row.names=FALSE)
# Aggregate counts only; do not redistribute the full third-party interaction source.
qa<-data.frame(metric=c("source_rows","exact_focal_rows","exact_focal_butterflies","focal_binomial_plant_rows","distinct_input_plant_binomials","unambiguous_wcvp_binomials","distinct_resolved_distributed_plant_ids","distinct_resolved_butterfly_plant_pairs","conflicting_plant_region_origins_quarantined"),
value=c(nrow(v),nrow(focal),length(unique(focal$Pollinator_accepted_name)),nrow(focal_bin),nrow(cross),sum(cross$status=="resolved"),length(unique(a$accepted_id)),nrow(unique(a[c("Pollinator_accepted_name","accepted_id")])),length(bad)))
write.csv(qa,file.path(out,"source_taxonomy_qa.csv"),row.names=FALSE)
cat("ADULT_PARTNER_SOURCE_RESOLVED=",sum(stats$resolved_distributed_plant_species>0),"\n",sep="")
