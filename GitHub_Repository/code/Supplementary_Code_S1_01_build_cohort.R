# Supplementary Code S1 (part 1): reconstruct the NHANES 2001-2010 medication-defined cohorts.
# Place the 65 public-use files listed in data_manifest.csv (in the repository root) in a folder named 'data'
# in the working directory; outputs are written to 'results/'.
# R version 4.6.0; packages: foreign, readr, dplyr.

suppressPackageStartupMessages({library(foreign); library(readr); library(dplyr)})
dir <- 'data'
out_dir <- 'results'
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)
cycles <- list(
 B=list(year='2001',demo='DEMO_B.XPT',vid='VID_B.XPT',rx='RXQ_RX_B.XPT',mcq='MCQ_B.XPT',mort='NHANES_2001_2002_MORT_2019_PUBLIC.dat',bmx='BMX_B.xpt',paq='PAQ_B.xpt',paqiaf='PAQIAF_B.xpt',lab='L40_B.xpt',bpq='BPQ_B.xpt',diq='DIQ_B.xpt',dsq1='DSQ1_B.xpt',dsq2='DSQ2_B.xpt',ids=NA),
 C=list(year='2003',demo='DEMO_C.XPT',vid='VID_C.XPT',rx='RXQ_RX_C.XPT',mcq='MCQ_C.XPT',mort='NHANES_2003_2004_MORT_2019_PUBLIC.dat',bmx='BMX_C.xpt',paq='PAQ_C.xpt',paqiaf='PAQIAF_C.xpt',lab='L40_C.xpt',bpq='BPQ_C.xpt',diq='DIQ_C.xpt',dsq1='DSQ1_C.xpt',dsq2='DSQ2_C.xpt',ids=NA),
 D=list(year='2005',demo='DEMO_D.XPT',vid='VID_D.XPT',rx='RXQ_RX_D.XPT',mcq='MCQ_D.XPT',mort='NHANES_2005_2006_MORT_2019_PUBLIC.dat',bmx='BMX_D.xpt',paq='PAQ_D.xpt',paqiaf='PAQIAF_D.xpt',lab='BIOPRO_D.xpt',bpq='BPQ_D.xpt',diq='DIQ_D.xpt',dsq1='DSQ1_D.xpt',dsq2='DSQ2_D.xpt',ids=NA),
 E=list(year='2007',demo='DEMO_E.XPT',vid='VID_E.XPT',rx='RXQ_RX_E.XPT',mcq='MCQ_E.XPT',mort='NHANES_2007_2008_MORT_2019_PUBLIC.dat',bmx='BMX_E.xpt',paq='PAQ_E.xpt',paqiaf=NA,lab='BIOPRO_E.xpt',bpq='BPQ_E.xpt',diq='DIQ_E.xpt',dsq1=NA,dsq2=NA,ids='DSQIDS_E.xpt',dsqtot='DSQTOT_E.xpt'),
 F=list(year='2009',demo='DEMO_F.XPT',vid='VID_F.XPT',rx='RXQ_RX_F.XPT',mcq='MCQ_F.XPT',mort='NHANES_2009_2010_MORT_2019_PUBLIC.dat',bmx='BMX_F.xpt',paq='PAQ_F.xpt',paqiaf=NA,lab='BIOPRO_F.xpt',bpq='BPQ_F.xpt',diq='DIQ_F.xpt',dsq1=NA,dsq2=NA,ids='DSQIDS_F.xpt',dsqtot='DSQTOT_F.xpt')
)
# supplement db
dspi<-read.xport(file.path(dir,'DSPI.xpt'))[,c('DSDPID','DSDSUPID')]
dsii<-read.xport(file.path(dir,'DSII.xpt'))[,c('DSDPID','DSDINGR')]
vd_ids<-unique(dsii$DSDPID[dsii$DSDINGR=='VITAMIN D'])
vd_suppids<-unique(dspi$DSDSUPID[dspi$DSDPID %in% vd_ids])
num<-function(x){x[!is.na(x)&x%in%c(7777,9999,77777,99999)]<-NA; x}
drugpat <- 'LEVODOPA|BROMOCRIPTINE|PRAMIPEXOLE|ROPINIROLE|PERGOLIDE|ROTIGOTINE|SELEGILINE|RASAGILINE|ENTACAPONE|TOLCAPONE|APOMORPHINE'
da_pat <- 'BROMOCRIPTINE|PRAMIPEXOLE|ROPINIROLE|PERGOLIDE|ROTIGOTINE|APOMORPHINE'; maob_pat <- 'SELEGILINE|RASAGILINE'; comt_pat <- 'ENTACAPONE|TOLCAPONE'
outs<-list()
for(nm in names(cycles)){
 cfg<-cycles[[nm]]
 demo<-read.xport(file.path(dir,cfg$demo))[,c('SEQN','RIDAGEYR','WTMEC2YR','SDMVPSU','SDMVSTRA','RIDEXMON','RIAGENDR','RIDRETH1','DMDEDUC2','INDFMPIR')]
 names(demo)<-c('SEQN','age','wt_mec','psu','strata','season','sex','race','educ','pir')
 vid<-read.xport(file.path(dir,cfg$vid)); vdcol<-if('LBDVIDMS'%in%names(vid))'LBDVIDMS' else 'LBXVIDMS'; vd<-vid[,c('SEQN',vdcol)]; names(vd)[2]<-'vitd'
 bmx<-read.xport(file.path(dir,cfg$bmx))[,c('SEQN','BMXBMI')]; names(bmx)[2]<-'bmi'
 # prescription meds
 rx<-read.xport(file.path(dir,cfg$rx)); dcol<-if('RXD240B'%in%names(rx))'RXD240B' else 'RXDDRUG'; rx<-data.frame(SEQN=rx$SEQN,drug=as.character(rx[[dcol]]),code=as.character(rx$RXDDRGID),stringsAsFactors=FALSE)
 mm<-rx[grepl(drugpat,rx$drug,ignore.case=TRUE),]
 mm$levodopa<-grepl('LEVODOPA|CARBIDOPA',mm$drug,ignore.case=TRUE); mm$da<-grepl(da_pat,mm$drug,ignore.case=TRUE); mm$maob<-grepl(maob_pat,mm$drug,ignore.case=TRUE); mm$comt<-grepl(comt_pat,mm$drug,ignore.case=TRUE)
 med<-mm%>%group_by(SEQN)%>%summarise(levodopa=any(levodopa),da=any(da),maob=any(maob),comt=any(comt),.groups='drop')%>%mutate(nclasses=levodopa+da+maob+comt,da_mono=da&!levodopa&!maob&!comt,highspec=levodopa|maob|comt|(nclasses>=2))
 # cancer
 mcq<-read.xport(file.path(dir,cfg$mcq)); cc<-c('SEQN',intersect(c('MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D','MCQ160B','MCQ160C','MCQ160F'),names(mcq))); mcq<-mcq[,cc]
 mtypes<-as.matrix(mcq[,grep('MCQ230',names(mcq)),drop=FALSE]); mcq$non_nmsc<-mcq$MCQ220==1 & apply(mtypes,1,function(z) any(!is.na(z)&z!=32))
 # comorbidities
 bpq<-read.xport(file.path(dir,cfg$bpq)); if('BPQ020'%in%names(bpq)) bpq<-bpq[,c('SEQN','BPQ020')] else bpq<-data.frame(SEQN=bpq$SEQN,BPQ020=NA)
 diq<-read.xport(file.path(dir,cfg$diq)); if('DIQ010'%in%names(diq)) diq<-diq[,c('SEQN','DIQ010')] else diq<-data.frame(SEQN=diq$SEQN,DIQ010=NA)
 # creatinine
 lab<-read.xport(file.path(dir,cfg$lab)); scrcol<-if('LBXSCR'%in%names(lab))'LBXSCR' else 'LBDSCR'; lab<-lab[,c('SEQN',scrcol)]; names(lab)[2]<-'scr'
 # physical activity
 paq<-read.xport(file.path(dir,cfg$paq))
 if(nm %in% c('B','C','D')){
   paqiaf<-read.xport(file.path(dir,cfg$paqiaf)); paqiaf$PADTIMES<-num(paqiaf$PADTIMES); paqiaf$PADDURAT<-num(paqiaf$PADDURAT)
   pa<-paqiaf%>%group_by(SEQN)%>%summarise(pa=sum(PADTIMES*PADDURAT,na.rm=TRUE)/4.345,.groups='drop')
 } else {
   pa<-data.frame(SEQN=paq$SEQN,pa=ifelse(paq$PAQ605==1,num(paq$PAQ610)*num(paq$PAD615),ifelse(paq$PAQ605==2,0,NA))+
                   ifelse(paq$PAQ620==1,num(paq$PAQ625)*num(paq$PAD630),ifelse(paq$PAQ620==2,0,NA))+
                   ifelse(paq$PAQ635==1,num(paq$PAQ640)*num(paq$PAD645),ifelse(paq$PAQ635==2,0,NA))+
                   ifelse(paq$PAQ650==1,num(paq$PAQ655)*num(paq$PAD660),ifelse(paq$PAQ650==2,0,NA))+
                   ifelse(paq$PAQ665==1,num(paq$PAQ670)*num(paq$PAD675),ifelse(paq$PAQ665==2,0,NA)))
 }
 # supplement use
 if(nm %in% c('B','C','D')){
   ds1<-read.xport(file.path(dir,cfg$dsq1)); ds2<-read.xport(file.path(dir,cfg$dsq2)); vf<-ds2%>%group_by(SEQN)%>%summarise(vd_any=any(DSDSUPID %in% vd_suppids),.groups='drop'); supp<-ds1[,c('SEQN','DSD010')]%>%left_join(vf,by='SEQN'); supp$vdsupp<-ifelse(supp$DSD010==1,ifelse(is.na(supp$vd_any),FALSE,supp$vd_any),ifelse(supp$DSD010==2,FALSE,NA))
 } else {
   dsq<-read.xport(file.path(dir,cfg$dsqtot)); ids<-read.xport(file.path(dir,cfg$ids)); vf<-ids%>%group_by(SEQN)%>%summarise(vd_any=any(DSDSUPID %in% vd_suppids),.groups='drop'); supp<-dsq[,c('SEQN','DSD010','DSQTVD')]%>%left_join(vf,by='SEQN'); supp$vdsupp<-ifelse(supp$DSD010==1,(ifelse(is.na(supp$vd_any),FALSE,supp$vd_any)|(!is.na(supp$DSQTVD)&supp$DSQTVD>0)),ifelse(supp$DSD010==2,FALSE,NA))
 }
 # mortality
 mort<-read_fwf(file.path(dir,cfg$mort),col_types='iiiiiiii',fwf_cols(seqn=c(1,6),eligstat=c(15,15),mortstat=c(16,16),ucod_leading=c(17,19),diabetes=c(20,20),hyperten=c(21,21),permth_int=c(43,45),permth_exm=c(46,48)),na=c('','.'))
 mort<-mort[,c('seqn','eligstat','mortstat','permth_int','permth_exm')]; names(mort)[1]<-'SEQN'
 x<-demo%>%left_join(vd,by='SEQN')%>%left_join(bmx,by='SEQN')%>%left_join(med,by='SEQN')%>%left_join(mcq,by='SEQN')%>%left_join(bpq,by='SEQN')%>%left_join(diq,by='SEQN')%>%left_join(lab,by='SEQN')%>%left_join(pa,by='SEQN')%>%left_join(supp[,c('SEQN','vdsupp')],by='SEQN')%>%left_join(mort,by='SEQN')%>%mutate(cycle=nm)
 outs[[nm]]<-x
}
all<-bind_rows(outs); all<-all%>%mutate(pa=ifelse(cycle %in% c('B','C','D') & is.na(pa),0,pa))
# eGFR CKD-EPI 2021
ckd21<-function(scr,age,sex){k<-ifelse(sex==2,0.7,0.9); a<-ifelse(sex==2,-0.241,-0.302); 142*pmin(scr/k,1)^a*pmax(scr/k,1)^-1.200*0.9938^age*ifelse(sex==2,1.012,1)}
all<-all%>%mutate(egfr=ckd21(scr,age,sex),hypertension=BPQ020==1,diabetes=DIQ010==1,chd=MCQ160C==1,stroke=MCQ160F==1,hf=MCQ160B==1,w10=wt_mec/5)
# vitamin categories
all<-all%>%mutate(vitd_cat=cut(vitd,c(-Inf,50,75,Inf),labels=c('Deficient','Insufficient','Sufficient'),right=FALSE))
final84<-all%>%filter(!is.na(highspec),!is.na(age),age>=40,!is.na(vitd),!non_nmsc,eligstat==1,permth_exm>0) # MEC-based follow-up, matching Methods
retain107<-all%>%filter(!is.na(highspec),!is.na(age),age>=40,!is.na(vitd),eligstat==1,permth_exm>0) # MEC-based follow-up, matching Methods

# Cohort flow counts (reproduces Figure 1)
flow_med <- !is.na(all$highspec)
flow_age <- flow_med & !is.na(all$age) & all$age >= 40
flow_vitd <- flow_age & !is.na(all$vitd)
stopifnot(sum(flow_vitd & is.na(all$non_nmsc)) == 0)
flow_cancer <- flow_vitd & !all$non_nmsc
flow_ndi <- flow_cancer & !is.na(all$eligstat) & all$eligstat == 1 & !is.na(all$permth_exm) & all$permth_exm > 0
stopifnot(sum(flow_ndi) == nrow(final84))
cohort_flow <- data.frame(
  step=c('Medication-identified','Age <40 years excluded','Missing baseline 25(OH)D excluded',
         'Malignancy other than NMSC excluded','NDI ineligible or follow-up <=0 excluded',
         'Final analytic cohort'),
  n=c(sum(flow_med),sum(flow_med & !flow_age),sum(flow_age & !flow_vitd),
      sum(flow_vitd & !flow_cancer),sum(flow_cancer & !flow_ndi),sum(flow_ndi))
)
write.csv(cohort_flow,file.path(out_dir,'cohort_flow.csv'),row.names=FALSE)
print(cohort_flow,row.names=FALSE)
write.csv(all,file.path(out_dir,'all_analysis_vars.csv'),row.names=FALSE)
write.csv(final84,file.path(out_dir,'analysis84.csv'),row.names=FALSE)
write.csv(retain107,file.path(out_dir,'retain107.csv'),row.names=FALSE)
cat('all',nrow(all),'final84',nrow(final84),'retain107',nrow(retain107),'\n')
# descriptive checks
cat('Age mean/sd',mean(final84$age),sd(final84$age),'\n'); cat('Female',sum(final84$sex==2),round(100*mean(final84$sex==2),1),'\n')
print(table(final84$race)/nrow(final84)*100); cat('Educ table\n'); print(table(final84$educ,useNA='ifany'))
cat('PIR',mean(final84$pir,na.rm=T),sd(final84$pir,na.rm=T),'missing',sum(is.na(final84$pir)),'\n')
cat('BMI',mean(final84$bmi,na.rm=T),sd(final84$bmi,na.rm=T),'missing',sum(is.na(final84$bmi)),'\n')
cat('PA',mean(final84$pa,na.rm=T),sd(final84$pa,na.rm=T),'missing',sum(is.na(final84$pa)),'\n')
cat('vdsupp',table(final84$vdsupp,useNA='ifany'),'\n')
cat('eGFR',mean(final84$egfr,na.rm=T),sd(final84$egfr,na.rm=T),'missing',sum(is.na(final84$egfr)),'\n')
cat('Comorb:',sum(final84$hypertension,na.rm=T),sum(final84$diabetes,na.rm=T),sum(final84$chd,na.rm=T),sum(final84$stroke,na.rm=T),sum(final84$hf,na.rm=T),' missing:',sum(is.na(final84$hypertension)),sum(is.na(final84$diabetes)),sum(is.na(final84$chd)),sum(is.na(final84$stroke)),sum(is.na(final84$hf)),'\n')


