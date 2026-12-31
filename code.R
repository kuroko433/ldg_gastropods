
#### optional
######## working directory ##########

wd <- "C:/Users/halex/OneDrive/Documentos/Programacion/R scripts/R Diversidad/ldg_gastropods/ldg_gastropods"

setwd(wd)

rm(wd)

##### packages #######

library(readxl)
library(intervals)
library(dplyr)
library(igraph)
library(bipartite)
library(vegan)
library(lawstat)
library(ranger)
library(tuneRanger)
library(pdp)
library(usdm)
library(ape)
library(picante)
library(mapdata)
library(paleotree)
######## occurrences ######

atl <- read_xlsx("databases/ocurrences/atlantic_ocurrences.xlsx")

pac <- read_xlsx("databases/ocurrences/pacific_ocurrences.xlsx")


###### environment ########

atl_env <- read_xlsx("databases/environment/atl_env.xlsx")

pac_env <- read_xlsx("databases/environment/pa_env.xlsx")




##### to save results ########

dir.create("figures")


##### sampling points (map in figure 1) ####

png("figures/sample_points_figure_1.png",width=700,height=900)
map('worldHires',fill=T,col="gray",bg="white",xlim = c(-173,-25),
    resolution = 2)
points(atl$Lon,atl$Lat,pch=21,bg="#698B22",cex=2)
points(pac$Lon,pac$Lat,pch=21,bg="dodgerblue4",cex=2)
dev.off()

###### data sorting ######
### deleting sp.

atl<-atl[!(atl$Accepted_sp=='sp.'),]
pac<-pac[!(pac$Accepted_sp=='sp.'),]

########### Pacific
#species
pa_points.sp<-paste(pac$Accepted_gen,pac$Accepted_sp)
pa_points.sp<-cbind(pa_points.sp,pac$Lat,pac$Lon)
pa_points.sp<-as.data.frame(pa_points.sp)

#genus
pa_points.gen<-cbind(pac$Accepted_gen,
                     pac$Lat,pac$Lon,pac$Genus_age)
pa_points.gen<-as.data.frame(pa_points.gen)

#family

pa_points.fam<-cbind(pac$Accepted_fam,pac$Lat,pac$Lon)
pa_points.fam<-as.data.frame(pa_points.fam)

#column names
colnames(pa_points.sp)<-c("species","lat","lon")
colnames(pa_points.gen)<-c("genus","lat","lon","genus_age")
colnames(pa_points.fam)<-c("family","lat","lon")

#character->numeric
pa_points.fam$lat<-as.numeric(pa_points.fam$lat)
pa_points.fam$lon<-as.numeric(pa_points.fam$lon)

pa_points.gen$lat<-as.numeric(pa_points.gen$lat)
pa_points.gen$lon<-as.numeric(pa_points.gen$lon)
pa_points.gen$genus_age<-as.numeric(pa_points.gen$genus_age)

pa_points.sp$lat<-as.numeric(pa_points.sp$lat)
pa_points.sp$lon<-as.numeric(pa_points.sp$lon)


####### Atlantic
#species
atl_points.sp<-paste(atl$Accepted_gen,atl$Accepted_sp)
atl_points.sp<-cbind(atl_points.sp,atl$Lat,atl$Lon)
atl_points.sp<-as.data.frame(atl_points.sp)

#genus
atl_points.gen<-cbind(atl$Accepted_gen,
                      atl$Lat,atl$Lon,atl$Genus_age)
atl_points.gen<-as.data.frame(atl_points.gen)

#family
atl_points.fam<-cbind(atl$Accepted_family,atl$Lat,atl$Lon)
atl_points.fam<-as.data.frame(atl_points.fam)

#column names
colnames(atl_points.sp)<-c("species","lat","lon")
colnames(atl_points.gen)<-c("genus","lat","lon","genus_age")
colnames(atl_points.fam)<-c("family","lat","lon")

#caracter->numeric
atl_points.fam$lat<-as.numeric(atl_points.fam$lat)
atl_points.fam$lon<-as.numeric(atl_points.fam$lon)

atl_points.gen$lat<-as.numeric(atl_points.gen$lat)
atl_points.gen$lon<-as.numeric(atl_points.gen$lon)
atl_points.gen$genus_age<-as.numeric(atl_points.gen$genus_age)

atl_points.sp$lat<-as.numeric(atl_points.sp$lat)
atl_points.sp$lon<-as.numeric(atl_points.sp$lon)

########## LDG for species #######

############Pacific
pa_sp_lims=group_by(pa_points.sp,species) %>% summarise(lats=min(lat),latN=max(lat))
pa_sp_lats=Intervals(c(pa_sp_lims$lats,pa_sp_lims$latN))
pa_int.min=seq(58,-54,by=-0.5)
pa_int.max=seq(57,-55,by=-0.5)
pa_int.mid=(pa_int.min+pa_int.max)/2
pa_lat.bins=Intervals(c(pa_int.max,pa_int.min))
pa_sp_juntos=interval_overlap(pa_sp_lats,pa_lat.bins)
pa_sp_lmat=matrix(0,ncol=length(pa_int.min),nrow=nrow(pa_sp_lims))
rownames(pa_sp_lmat)=pa_sp_lims$species
colnames(pa_sp_lmat)=pa_int.min
for(u in 1:nrow(pa_sp_lmat))
{
  pa_sp_lmat[u,pa_sp_juntos[[u]]]=1
}
pa_sp_lmat.2<-as.data.frame(pa_sp_lmat)
pa_sp_lmat.2<-t(pa_sp_lmat.2)
pa_xlat=seq(58,-54,by=-0.5)
pa_latrich_sp=apply(pa_sp_lmat.2,1,sum,na.rm=T)
pa_latrich_sp[pa_latrich_sp==0]=NA

##############atlantic
atl_sp_lims=group_by(atl_points.sp,species) %>% summarise(lats=min(lat),latN=max(lat))
atl_sp_lats=Intervals(c(atl_sp_lims$lats,atl_sp_lims$latN))
atl_int.min=seq(47,-47,by=-0.5)
atl_int.max=seq(46,-48,by=-0.5)
atl_int.mid=(atl_int.min+atl_int.max)/2
atl_lat.bins=Intervals(c(atl_int.max,atl_int.min))
atl_sp_juntos=interval_overlap(atl_sp_lats,atl_lat.bins)
atl_sp_lmat=matrix(0,ncol=length(atl_int.min),nrow=nrow(atl_sp_lims))
rownames(atl_sp_lmat)=atl_sp_lims$species
colnames(atl_sp_lmat)=atl_int.min
for(u in 1:nrow(atl_sp_lmat))
{
  atl_sp_lmat[u,atl_sp_juntos[[u]]]=1
}
atl_sp_lmat.2<-as.data.frame(atl_sp_lmat)
atl_sp_lmat.2<-t(atl_sp_lmat.2)
atl_xlat=seq(47,-47,by=-0.5)
atl_latrich_sp=apply(atl_sp_lmat.2,1,sum,na.rm=T)
atl_latrich_sp[atl_latrich_sp==0]=NA

####### LDGs in figure 1 ############

pdf("figures/lgd_both_oceans_figure_1.pdf",width = 8,height = 5)
par(mfrow=c(1,2),mar=c(5,5,1,2))
plot(pa_xlat,pa_latrich_sp,las=1,type="l",lwd=2, col="dodgerblue4"
     ,ylab="Species Richness",xlab="Latitude",bty="n",yaxt="n",xaxt="n",
     xlim=c(-60,60),ylim=c(0,130))
axis(2,las=2,at=c(seq(0,130,by=26)),labels=c(seq(0,130,by=26)))
axis(1,las=1,at=c(seq(-60,60,by=20)),labels=c(seq(-60,60,by=20)),cex.axis=0.8)
legend("left",c("Pacific","Atlantic")
       ,horiz=F,bty="n",lty=c(1,1),lwd=2,col = c("dodgerblue4","#698B22"))
par(new=F,mar=c(5,2,1,5))
plot(atl_xlat,atl_latrich_sp,las=1,type="l",lwd=2, col="#698B22"
     ,ylab="",xlab="Latitude",bty="n",yaxt="n",xaxt="n",
     xlim=c(-60,60),ylim=c(0,130))
axis(4,las=2,at=c(seq(0,130,by=26)),labels=c(seq(0,130,by=26)))
axis(1,las=1,at=c(seq(-60,60,by=20)),labels=c(seq(-60,60,by=20)),cex.axis=0.8)
mtext("Species Richness",4,line = 2.5,cex=1)
dev.off()


###### bioregionalization atlantic (the lines in figure 1) ######
set.seed(123)
atl_sp_lmat.2.graph=graph_from_incidence_matrix(atl_sp_lmat.2);is_bipartite(atl_sp_lmat.2.graph)
atl_Q.mod=cluster_infomap(atl_sp_lmat.2.graph)$modularity

atl_matrices.nulls=shuffle.web(atl_sp_lmat.2,N=1000,legacy=F)
atl_Q.nulls=sapply(atl_matrices.nulls, function(x) cluster_infomap(graph_from_incidence_matrix(x))$modularity)
quantile(atl_Q.nulls,0.025);quantile(atl_Q.nulls,0.975)
ecdf(atl_Q.nulls)(atl_Q.mod)

atl_bioregions.infomap=cluster_infomap(atl_sp_lmat.2.graph)$membership[1:nrow(atl_sp_lmat.2)]
table(atl_bioregions.infomap)
bioregions.names=data.frame(clust=c(1:13),cols=c("SN",
                                                 "T",
                                                 "TFN",
                                                 "TCN",
                                                 "ANT",
                                                 "T",
                                                 "PNB",
                                                 "T",
                                                 "T",
                                                 "ATS",
                                                 "TCS",
                                                 "GPN",
                                                 "T"))
atl_bioregions.zones=data.frame(bioregion=bioregions.names$cols[match(atl_bioregions.infomap,bioregions.names$clust)])
atl_bioregions.zones$Lat=atl_xlat

###### bioregionalization pacific (the lines in figure 1) ######
set.seed(234)
pa_sp_lmat.2.graph=graph_from_incidence_matrix(pa_sp_lmat.2);is_bipartite(pa_sp_lmat.2.graph)
pa_Q.mod=cluster_infomap(pa_sp_lmat.2.graph)$modularity

pa_matrices.nulls=shuffle.web(pa_sp_lmat.2,N=1000,legacy=F)
pa_Q.nulls=sapply(pa_matrices.nulls, function(x) cluster_infomap(graph_from_incidence_matrix(x))$modularity)
quantile(pa_Q.nulls,0.025);quantile(pa_Q.nulls,0.975)
ecdf(pa_Q.nulls)(pa_Q.mod)

pa_bioregions.infomap=cluster_infomap(pa_sp_lmat.2.graph)$membership[1:nrow(pa_sp_lmat.2)]
table(pa_bioregions.infomap)

bioregions.names_pa=data.frame(clust=c(1:9),cols=c("PN",
                                                   "C",
                                                   "PTC",
                                                   "T",
                                                   "T",
                                                   "PTS",
                                                   "PS",
                                                   "M",
                                                   "T"))
pa_bioregions.zones=data.frame(bioregion=bioregions.names_pa$cols[match(pa_bioregions.infomap,bioregions.names_pa$clust)])
pa_bioregions.zones$Lat=pa_xlat



###### Miao test ######
atl_spdens=rep(atl_int.mid,atl_latrich_sp) ##Atlantic
pa_spdens=rep(pa_int.mid,pa_latrich_sp) ##Pacific

### the test
atl_sym=symmetry.test(atl_spdens, boot = F)##Atlantic
atl_sym##atlantic
ap_sym=symmetry.test(pa_spdens, boot = F)##Pacific
ap_sym


###### genus age per latitudinal band ######
#Pacific
pa_gen_lims=group_by(pa_points.gen,genus) %>% summarise(lats=min(lat),latN=max(lat),age=max(genus_age))

pa_gen_lats=Intervals(c(pa_gen_lims$lats,pa_gen_lims$latN))
pa_gen_juntos=interval_overlap(pa_gen_lats,pa_lat.bins)
pa_gen_lmat=matrix(0,ncol=length(pa_int.min),nrow=nrow(pa_gen_lims))
rownames(pa_gen_lmat)=pa_gen_lims$genus
colnames(pa_gen_lmat)=pa_int.min
for(u in 1:nrow(pa_gen_lmat))
{
  pa_gen_lmat[u,pa_gen_juntos[[u]]]=1
}
pa_gen_lmat.2<-as.data.frame(pa_gen_lmat)
pa_gen_lmat.2<-t(pa_gen_lmat.2)
pa_latrich_gen=apply(pa_gen_lmat.2,1,sum,na.rm=T)
pa_latrich_gen[pa_latrich_gen==0]=NA

pa_gen_lmat[pa_gen_lmat==0]=NA
pa_age_matrix<-pa_gen_lmat*(as.numeric(pa_gen_lims$age))
pa_age_matrix<-t(pa_age_matrix)
pa_age_matrix_median=apply(pa_age_matrix,1,median,na.rm=T)
pa_age_matrix_up=apply(pa_age_matrix,1,quantile,0.975,na.rm=T)
pa_age_matrix_low=apply(pa_age_matrix,1,quantile,0.025,na.rm=T)

#Atlantic
atl_gen_lims=group_by(atl_points.gen,genus) %>% summarise(lats=min(lat),latN=max(lat),age=max(genus_age))

atl_gen_lats=Intervals(c(atl_gen_lims$lats,atl_gen_lims$latN))
atl_gen_juntos=interval_overlap(atl_gen_lats,atl_lat.bins)
atl_gen_lmat=matrix(0,ncol=length(atl_int.min),nrow=nrow(atl_gen_lims))
rownames(atl_gen_lmat)=atl_gen_lims$genus
colnames(atl_gen_lmat)=atl_int.min
for(u in 1:nrow(atl_gen_lmat))
{
  atl_gen_lmat[u,atl_gen_juntos[[u]]]=1
}
atl_gen_lmat.2<-as.data.frame(atl_gen_lmat)
atl_gen_lmat.2<-t(atl_gen_lmat.2)
atl_latrich_gen=apply(atl_gen_lmat.2,1,sum,na.rm=T)
atl_latrich_gen[atl_latrich_gen==0]=NA

atl_gen_lmat[atl_gen_lmat==0]=NA
atl_age_matrix<-atl_gen_lmat*(as.numeric(atl_gen_lims$age))
atl_age_matrix<-t(atl_age_matrix)
atl_age_matrix_median=apply(atl_age_matrix,1,median,na.rm=T)
atl_age_matrix_up=apply(atl_age_matrix,1,quantile,0.975,na.rm=T)
atl_age_matrix_low=apply(atl_age_matrix,1,quantile,0.025,na.rm=T)

###### Atlantic phylogeny ######

atl_phylotable=data.frame(Class="Gastropoda",Order=atl$Accepted_order,
                          Family=atl$Accepted_family,
                          Genus=atl$Accepted_gen,Species=paste(atl$Accepted_gen,atl$Accepted_sp))
atl_phylotable<-atl_phylotable[!duplicated(atl_phylotable), ]
atl_phylotable<-atl_phylotable %>% arrange(atl_phylotable$Species)

atl_gast_tree=taxonTable2taxonTree(as.matrix(atl_phylotable))
atl_gast_tree.dicho=multi2di(atl_gast_tree) 


###### Pacific Phylogeny ######
pa_phylotable=data.frame(Class="Gastropoda",Order=pac$Accepted_order,
                         Family=pac$Accepted_fam,
                         Genus=pac$Accepted_gen,
                         Species=paste(pac$Accepted_gen,pac$Accepted_sp))

pa_phylotable<-pa_phylotable[!duplicated(pa_phylotable), ]
pa_phylotable<-pa_phylotable %>% arrange(pa_phylotable$Species)
pa_gast_tree=taxonTable2taxonTree(as.matrix(pa_phylotable))
pa_gast_tree.dicho=multi2di(pa_gast_tree) 

######## Atlantic Phylogenetic indices ###########

atl_sp_lmat.2=atl_sp_lmat
rownames(atl_sp_lmat.2)=gsub("\\s", "_", rownames(atl_sp_lmat))
atl_match.bins=match.phylo.comm(atl_gast_tree, t(atl_sp_lmat.2))

atl_PD=ses.pd(atl_match.bins$comm,atl_match.bins$phy,null.model="taxa.labels", runs=1000, include.root = F) 
atl_MPD=ses.mpd(atl_match.bins$comm,cophenetic(atl_match.bins$phy),null.model="taxa.labels",runs=1000)      
atl_VPD=taxondive(atl_match.bins$comm, cophenetic(atl_match.bins$phy))$Lambda


cor.test(atl_PD$pd.obs.z, atl_MPD$mpd.obs.z, method = "spearman")

####### Pacific Phylogenetic indices ##############

pa_sp_lmat.2=pa_sp_lmat
rownames(pa_sp_lmat.2)=gsub("\\s", "_", rownames(pa_sp_lmat))
pa_match.bins=match.phylo.comm(pa_gast_tree, t(pa_sp_lmat.2))

pa_PD=ses.pd(pa_match.bins$comm,pa_match.bins$phy,null.model="taxa.labels", runs=1000, include.root = F)
pa_MPD=ses.mpd(pa_match.bins$comm,cophenetic(pa_match.bins$phy),null.model="taxa.labels",runs=1000)      
pa_VPD=taxondive(pa_match.bins$comm, cophenetic(pa_match.bins$phy))$Lambda

cor.test(pa_PD$pd.obs.z, pa_MPD$mpd.obs.z, method = "spearman")

###### atl_VIF ######
atl_age_rich<-data.frame(mean_age=log10(atl_age_matrix_median),low_age=log10(atl_age_matrix_low),
                         up_age=log10(atl_age_matrix_up),richness=atl_latrich_sp)
atl_env=cbind(atl_env,atl_age_rich)
atl_env=cbind(atl_env,atl_PD$pd.obs.z,atl_MPD$mpd.obs.z,atl_VPD)
atl_tvif=vifstep(cbind(atl_env[,-c(1,2,16)]),th=10)
atl_tvif  ## 'best variables'
atl_goodvars=atl_tvif@results$Variables
atl_env.target=cbind(atl_env[names(atl_env)%in%atl_goodvars])
colnames(atl_env.target)<-c("pH","nitrate","salinity","temp","range_phosphate","mean_pp",
                            "range_pp","mean_tide","median_age",
                            "low_age","up_age","PD","MPD","VPD")

atl_bioregion<-as.factor(atl_bioregions.zones$bioregion)
atl_env.target=cbind(atl_env.target,data.frame(richness=atl_latrich_sp,bio_zone=
                                                 atl_bioregion))

###### pa_VIF ######
pa_age_rich<-data.frame(mean_age=log10(pa_age_matrix_median),
                        up_age=log10(pa_age_matrix_up),
                        low_age=log10(pa_age_matrix_low),
                        PD=pa_PD$pd.obs.z,MPD=pa_MPD$mpd.obs.z,
                        VPD=pa_VPD)

pac_env<-cbind(pac_env,pa_age_rich)
pa_vif=vifstep(cbind(pac_env[,-c(1,2)]),th=10) 
pa_vif  ## 'best variables'
pa_goodvars=pa_vif@results$Variables
pa_env.target=cbind(pac_env[names(pac_env)%in%pa_goodvars])

pa_env.target=cbind(pa_env.target,data.frame(bioregion=as.factor(pa_bioregions.zones$bioregion),
                                             richness=pa_latrich_sp))

###### Random Forest atlantic ######
set.seed(123)
atl_task=makeRegrTask(data = as.data.frame(atl_env.target),target = "richness")
atl_task$type
atl_tun<-tuneRanger(atl_task,measure = list(mse),num.trees = 1000,
                      iters = 100)
atl_tun$recommended.pars
atl_tun$results
atl_tun<-atl_tun$recommended.pars
atl_tun
atl_mtry<-atl_tun$mtry
atl_sample<-atl_tun$sample.fraction
atl_node_size<-atl_tun$min.node.size

set.seed(123)
atl_rn<-ranger(richness~.,data = atl_env.target,
                 importance = "permutation",
                 num.trees = 1000,
                 mtry = atl_mtry,
                 min.node.size = atl_node_size,
                 sample.fraction = atl_sample)

atl_rn$variable.importance





