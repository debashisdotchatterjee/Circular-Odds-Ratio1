# Original arc-event circular odds ratio: simulation and circular::wind
# Run with source('original_circular_odds_analysis.R') in R/RStudio.
# Sys.setenv(COR_QUICK='1') for a smoke test; default is full study.
options(repos=c(CRAN='https://cloud.r-project.org'))
for(p in c('circular','ggplot2','zip')) if(!requireNamespace(p,quietly=TRUE)) install.packages(p)
stopifnot(all(vapply(c('circular','ggplot2','zip'),requireNamespace,logical(1),quietly=TRUE)))
library(ggplot2)
quick <- identical(Sys.getenv('COR_QUICK'),'1')
R <- if(quick) 5L else 250L; B <- if(quick) 19L else 199L
M <- if(quick) 12L else 24L; lambda <- .5
out <- file.path(getwd(),if(quick) 'original_COR_quick' else 'original_COR_results')
for(d in c('figures','tables','data','checkpoints')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
wrap <- function(x) x %% (2*pi)
grid <- 2*pi*(seq_len(M)-.5)/M
mem <- function(x,h,g=grid) 1*(abs((outer(x,g,'-')+pi)%%(2*pi)-pi)<=h)
cells <- function(A,C){n<-nrow(A); q<-crossprod(A,C); s<-matrix(colSums(A),ncol(A),ncol(C)); t<-matrix(colSums(C),ncol(A),ncol(C),byrow=TRUE); list(q,s-q,t-q,n-s-t+q)}
lor <- function(z,l=lambda) log(z[[1]]+l)-log(z[[2]]+l)-log(z[[3]]+l)+log(z[[4]]+l)
energy <- function(A,C) mean(lor(cells(A,C))^2)
perm <- function(A,C,B){obs<-energy(A,C); null<-replicate(B,energy(A,C[sample.int(nrow(C)),,drop=FALSE])); (1+sum(null>=obs))/(B+1)}
# Rejection sampling: f=(1+rho*cos(theta-phi-delta))/(4*pi^2).
generate <- function(n,rho,delta){x<-y<-numeric(); while(length(x)<n){m<-max(100L,ceiling(2*(n-length(x)))); a<-runif(m,0,2*pi); b<-runif(m,0,2*pi); ok<-runif(m)*(1+abs(rho))<=1+rho*cos(a-b-delta); x<-c(x,a[ok]); y<-c(y,b[ok])}; list(x=x[seq_len(n)],y=y[seq_len(n)])}
probs <- function(h,rho,delta,g=grid){w<-h/pi; q<-w^2+rho*(sin(h)/pi)^2*cos(outer(g,g,'-')-delta); list(q,w-q,w-q,1-2*w+q)}
truth <- function(h,rho,delta,g=grid) lor(probs(h,rho,delta,g),0)
progress <- function(i,total,start,label){elapsed<-as.numeric(difftime(Sys.time(),start,units='secs')); cat(sprintf('\r%s %d/%d (%5.1f%%) | elapsed %.1fs | ETA %.1fs',label,i,total,100*i/total,elapsed,elapsed/max(i,1)*(total-i))); flush.console(); if(i==total) cat('\n')}
writecsv <- function(x,name) write.csv(x,file.path(out,'tables',paste0(name,'.csv')),row.names=FALSE)
checkpoint <- function(path,fun){if(file.exists(path)) return(readRDS(path)); z<-fun(); tmp<-paste0(path,'.tmp'); saveRDS(z,tmp); if(!file.rename(tmp,path)) stop('Checkpoint rename failed'); z}
# Elementary identities and rotation check.
set.seed(123); d<-generate(200,.6,.7); h<-pi/3
stopifnot(max(abs(lor(cells(mem(d$x,h),mem(d$y,h)))-lor(cells(mem(wrap(d$x+.3),h,grid+.3),mem(wrap(d$y-.7),h,grid-.7)))))<1e-10)
stopifnot(max(abs(truth(h,0,0)))<1e-10)
sc <- data.frame(scenario=c('Independent','Moderate association','Strong shifted association'),rho=c(0,.45,.8),delta=c(0,0,pi/3))
ns<-c(200L,500L,1000L); H<-c(pi/6,pi/3,pi/2)
# Simulation: single-width tests, not a new multiscale test.
rows<-list(); i<-0L; total<-nrow(sc)*length(ns)*R; start<-Sys.time()
for(s in seq_len(nrow(sc))) for(n in ns) for(j in seq_len(R)){
 i<-i+1L; path<-file.path(out,'checkpoints',sprintf('fixed_%d_%d_%d.rds',s,n,j))
 rows[[i]]<-checkpoint(path,function(){set.seed(1000000*s+1000*n+j); a<-sc[s,]; d<-generate(n,a$rho,a$delta); do.call(rbind,lapply(H,function(h){A<-mem(d$x,h); C<-mem(d$y,h); z<-cells(A,C); L<-lor(z); T<-truth(h,a$rho,a$delta); # point (0,0)
  ct<-unlist(cells(mem(d$x,h,0),mem(d$y,h,0))); tr<-as.numeric(truth(h,a$rho,a$delta,0)); pp<-unlist(probs(h,a$rho,a$delta,0)); est<-as.numeric(lor(as.list(ct))); valid<-all(ct>0); raw<-if(valid) as.numeric(lor(as.list(ct),0)) else NA_real_; se<-if(valid) sqrt(sum(1/ct)) else NA_real_
  data.frame(scenario=a$scenario,n=n,replicate=j,h_deg=h*180/pi,p=perm(A,C,B),ISE=mean((L-T)^2),estimated_energy=mean(L^2),true_energy=mean(T^2),point_est=est,point_truth=tr,error=est-tr,raw_est=raw,valid_CI=valid,coverage=if(valid) abs(raw-tr)<=qnorm(.975)*se else NA,standardized=if(valid) sqrt(n)*(raw-tr)/sqrt(sum(1/pp)) else NA_real_,min_count=min(ct))}))}); progress(i,total,start,'Fixed-width simulation')}
sim<-do.call(rbind,rows); writecsv(sim,'simulation_replicates')
summ<-do.call(rbind,lapply(split(sim,list(sim$scenario,sim$n,sim$h_deg),drop=TRUE),function(z){p<-mean(z$p<=.05); data.frame(scenario=z$scenario[1],n=z$n[1],h_deg=z$h_deg[1],rejection=p,MCSE=sqrt(p*(1-p)/nrow(z)),bias=mean(z$error),RMSE=sqrt(mean(z$error^2)),ISE=mean(z$ISE),coverage=if(any(z$valid_CI))mean(z$coverage,na.rm=TRUE) else NA_real_,CI_available=mean(z$valid_CI),mean_energy=mean(z$estimated_energy),true_energy=z$true_energy[1])})); writecsv(summ,'simulation_summary')
# Shrinking arc: nh^2 -> infinity. Target is log(1+rho) at (0,0).
rows<-list(); i<-0L; nn<-c(500L,2000L,8000L,32000L); start<-Sys.time()
for(n in nn) for(j in seq_len(R)){i<-i+1L; rows[[i]]<-checkpoint(file.path(out,'checkpoints',sprintf('local_%d_%d.rds',n,j)),function(){set.seed(9000000+n*10+j); d<-generate(n,.65,0); h<-2*n^(-1/5); est<-as.numeric(lor(cells(mem(d$x,h,0),mem(d$y,h,0)))); t<-log(1.65); data.frame(n=n,replicate=j,h_deg=h*180/pi,nh2=n*h^2,estimate=est,target=t,finite_truth=as.numeric(truth(h,.65,0,0)),error=est-t,OR_est=exp(est),OR_target=1.65)}); progress(i,length(nn)*R,start,'Shrinking-width simulation')}
local<-do.call(rbind,rows); writecsv(local,'shrinking_replicates'); lsumm<-do.call(rbind,lapply(split(local,local$n),function(z)data.frame(n=z$n[1],h_deg=z$h_deg[1],nh2=z$nh2[1],bias=mean(z$error),RMSE=sqrt(mean(z$error^2)),OR_bias=mean(z$OR_est-z$OR_target),OR_RMSE=sqrt(mean((z$OR_est-z$OR_target)^2)),finite_truth=z$finite_truth[1],target=z$target[1]))); writecsv(lsumm,'shrinking_summary')
th<-theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face='bold'),legend.position='bottom',strip.text=element_text(face='bold'))
saveplot<-function(p,name,w=8,h=5){ggsave(file.path(out,'figures',paste0(name,'.pdf')),p,width=w,height=h,device='pdf'); ggsave(file.path(out,'figures',paste0(name,'.png')),p,width=w,height=h,dpi=300)}
curves<-function(y,label){ggplot(summ,aes(n,.data[[y]],colour=factor(h_deg),group=factor(h_deg)))+geom_line()+geom_point()+facet_wrap(~scenario,scales='free_y')+labs(x='Sample size',y=label,colour='Arc half-width (deg)')+th}
saveplot(curves('rejection','Rejection probability')+geom_hline(yintercept=.05,linetype=2)+geom_errorbar(aes(ymin=pmax(0,rejection-1.96*MCSE),ymax=pmin(1,rejection+1.96*MCSE)),width=20),'simulation_power',10,5)
saveplot(curves('ISE','Mean integrated squared error'),'simulation_ISE',10,5)
saveplot(curves('RMSE','Pointwise RMSE'),'simulation_RMSE',10,5)
saveplot(curves('coverage','Conditional pointwise coverage')+geom_hline(yintercept=.95,linetype=2),'simulation_coverage',10,5)
qq <- subset(sim, valid_CI & n==max(ns) & abs(h_deg-60)<1e-7 & is.finite(standardized))
if(nrow(qq)==0L) { warning('No eligible 60-degree Q-Q observations; using all eligible widths.'); qq <- subset(sim, valid_CI & n==max(ns) & is.finite(standardized)) }
if(nrow(qq)>0L) saveplot(ggplot(qq,aes(sample=standardized))+stat_qq()+stat_qq_line(colour='#B72837')+facet_wrap(~scenario+h_deg)+labs(x='Normal quantile',y='Standardized log-odds error')+th,'normal_QQ',10,4) else warning('Q-Q plot skipped: no finite standardized errors.')
saveplot(ggplot(local,aes(factor(n),estimate))+geom_boxplot(fill='#B9D6E5',outlier.alpha=.3)+geom_hline(yintercept=log(1.65),colour='#B72837',linetype=2)+labs(x='Sample size',y='Estimated local log odds ratio')+th,'shrinking_consistency')
saveplot(ggplot(lsumm,aes(n,RMSE))+geom_line(colour='#245B75')+geom_point()+scale_x_log10()+labs(x='Sample size',y='RMSE relative to limiting log ratio')+th,'shrinking_RMSE')
# Deterministic small-arc limit and simulated surface recovery.
g<-2*pi*(seq_len(72)-.5)/72
mapframe<-function(z,g,h,kind){data.frame(expand.grid(alpha=g*180/pi,beta=g*180/pi),value=as.vector(z),width=sprintf('h = %.0f deg',h*180/pi),kind=kind)}
mapplot<-function(df,title){ggplot(df,aes(alpha,beta,fill=value))+geom_raster()+facet_grid(kind~width)+scale_fill_gradient2(low='#2458A6',mid='white',high='#B72837',midpoint=0)+scale_x_continuous(breaks=seq(0,360,90),expand=c(0,0))+scale_y_continuous(breaks=seq(0,360,90),expand=c(0,0))+coord_fixed()+labs(x='First angle (deg)',y='Second angle (deg)',fill='Log odds',title=title)+th}
set.seed(20261202); d<-generate(1000,.8,pi/3)
map<-do.call(rbind,lapply(H,function(h)rbind(mapframe(truth(h,.8,pi/3,g),g,h,'Population'),mapframe(lor(cells(mem(d$x,h,g),mem(d$y,h,g))),g,h,'Estimated')))); saveplot(mapplot(map,'Recovery of the circular odds surface'),'simulation_surfaces',10,7); writecsv(map,'simulation_surface_grid')
hs<-seq(.02,1.4,length.out=100); lim<-data.frame(h=hs,logOR=vapply(hs,function(h)as.numeric(truth(h,.65,0,0)),numeric(1))); writecsv(lim,'oracle_small_arc'); saveplot(ggplot(lim,aes(h,logOR))+geom_line(colour='#245B75')+geom_hline(yintercept=log(1.65),linetype=2,colour='#B72837')+labs(x='Arc half-width (radians)',y='Population log odds ratio')+th,'oracle_small_arc')
# Real data: documented five readings per day, chronological row order assumed.
e<-new.env(); data('wind',package='circular',envir=e); w<-as.numeric(as.data.frame(e$wind)[[1]]); stopifnot(length(w)==310,all(abs(w[is.finite(w)])<=2*pi+1e-6))
mat<-matrix(w,ncol=5,byrow=TRUE); real<-data.frame(day=rep(seq_len(nrow(mat)),each=4),occasion=rep(1:4,nrow(mat)),x=as.vector(t(mat[,1:4])),y=as.vector(t(mat[,2:5]))); real<-real[is.finite(real$x)&is.finite(real$y),]; real$x<-wrap(real$x); real$y<-wrap(real$y); stopifnot(nrow(real)>0)
write.csv(real,file.path(out,'data','wind_pairs_radians.csv'),row.names=FALSE)
cat('\nReal data: ',nrow(real),' complete within-day pairs\n',sep='')
mp<-lp<-stats<-list(); for(j in seq_along(H)){h<-H[j]; z<-cells(mem(real$x,h,g),mem(real$y,h,g)); L<-lor(z); mp[[j]]<-mapframe(L,g,h,'Wind'); m<-length(g); lag<-vapply(0:(m-1),function(k)mean(L[cbind(seq_len(m),((seq_len(m)-1+k)%%m)+1)]),numeric(1)); lp[[j]]<-data.frame(lag=(0:m)*360/m,value=c(lag,lag[1]),width=mp[[j]]$width[1]); stats[[j]]<-data.frame(n=nrow(real),h_deg=h*180/pi,energy=mean(L^2),sparse_fraction=mean(Reduce(pmin,z)<5),zero_fraction=mean(Reduce(pmin,z)==0),min_OR=exp(min(L)),max_OR=exp(max(L))); for(k in seq_along(z))mp[[j]][[c('N11','N10','N01','N00')[k]]]<-as.vector(z[[k]])}
mp<-do.call(rbind,mp); lp<-do.call(rbind,lp); writecsv(mp,'wind_odds_grid'); writecsv(lp,'wind_phase_lag'); writecsv(do.call(rbind,stats),'wind_summary'); saveplot(mapplot(mp,'Wind directions: local log odds ratios'),'wind_odds_maps',11,4.5)
saveplot(ggplot(lp,aes(lag,value,colour=width))+geom_hline(yintercept=0,linetype=2)+geom_line(linewidth=.8)+scale_x_continuous(breaks=seq(0,360,90))+labs(x='Relative angle (deg)',y='Mean log odds',colour=NULL)+th,'wind_phase_lag')
# Area-proportional rose sectors: radial coordinate sqrt(count).
rose<-rbind(data.frame(angle=real$x*180/pi,variable='Earlier direction'),data.frame(angle=real$y*180/pi,variable='Later direction'),data.frame(angle=wrap(real$y-real$x)*180/pi,variable='Angular difference')); rose$bin<-floor(rose$angle/15); rr<-as.data.frame(table(bin=factor(rose$bin,levels=0:23),variable=rose$variable)); rr$angle<-(as.numeric(as.character(rr$bin))+.5)*15; saveplot(ggplot(rr,aes(angle,sqrt(Freq)))+geom_col(width=15,fill='#376C91',colour='white')+coord_polar(start=0)+scale_x_continuous(limits=c(0,360),breaks=seq(0,270,90))+facet_wrap(~variable)+labs(x=NULL,y='Square root of frequency')+th,'wind_rose',10,4)
scatter<-expand.grid(ix=0:1,iy=0:1,row=seq_len(nrow(real))); scatter$x<-real$x[scatter$row]*180/pi+360*scatter$ix; scatter$y<-real$y[scatter$row]*180/pi+360*scatter$iy; saveplot(ggplot(scatter,aes(x,y))+geom_point(alpha=.45,size=1,colour='#245B75')+geom_vline(xintercept=360,linetype=2)+geom_hline(yintercept=360,linetype=2)+coord_fixed()+scale_x_continuous(breaks=seq(0,720,180))+scale_y_continuous(breaks=seq(0,720,180))+labs(x='Earlier direction (deg)',y='Later direction (deg)',title='Periodic extension of paired wind directions')+th,'wind_periodic_scatter',6,6)
# Save source documentation and run manifest.
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt')); writeLines(c(sprintf('quick=%s; R=%d; B=%d; M=%d; lambda=%.1f',quick,R,B,M,lambda),'Data: circular::wind; https://doi.org/10.1016/j.csda.2006.11.002','Assumes stored row order is chronological, five observations per day. Verify against source before publication.','Wind pairs overlap and may be serially dependent; results descriptive only. No iid p-values or confidence intervals for real data.','Simulation coverage conditional on all four cell counts being positive; availability reported separately.','Single-width tests are evaluated separately. No new multiscale procedure or bias correction.'),file.path(out,'README.txt'))
archive<-paste0(out,'.zip'); if(file.exists(archive))unlink(archive); zip::zipr(archive,list.files(out,full.names=TRUE),root=out); stopifnot(file.exists(archive)); cat('\nCompleted. Results ZIP: ',normalizePath(archive),'\n',sep='')
