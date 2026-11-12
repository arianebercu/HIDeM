### Code:
##' @title Illness-death model algorithm with M-splines baseline risk
##' @param b  parameters not fixed
##' @param bfix  parameters fixed
##' @param size_V number of parameters
##' @param size_spline number of splines parameters
##' @param fix0 indicators of fixed and unfixed parameters
##' @param ctime classification of subject according to their observations
##' @param N number of subjects
##' @param ve01 variables for transition 0 -->1 
##' @param ve02 variables for transition 0 -->2
##' @param ve12 variables for transition 1 -->2
##' @param dimnva01 number of variables for transition 0 -->1 
##' @param dimnva02 number of variables for transition 0 -->2
##' @param dimnva12 number of variables for transition 1 -->2
##' @param noVar indicator of variables on each transition
##' @param nvat01 number of variables for transition 0 -->1 
##' @param nvat02 number of variables for transition 0 -->2
##' @param nvat12 number of variables for transition 1 -->2
##' @param knots01 knots of transition 0 --> 1
##' @param knots02 knots of transition 0 --> 2
##' @param knots12 knots of transition 1 --> 2
##' @param ctime classification of subject according to their observations
##' @param N number of subjects
##' @param nknots01 number of knots for transition 0 -->1 
##' @param nknots02 number of knots for transition 0 -->2
##' @param nknots12 number of knots for transition 1 -->2
##' @param t0 time entry
##' @param t1 time L
##' @param t2 time R
##' @param t3 time of event/out
##' @param epsa control convergence parameter for beta 
##' @param epsb control convergence parameter for loglik
##' @param epsd control convergence for distance to minimum rdm
##' @param clustertype in which cluster to work
##' @param nproc number of cluster
##' @param maxiter Maximum number of iterations. The default is 200.
##' @param troncature indicator if troncature or not
##'  fix splines
#' @author R: Ariane Bercu <ariane.bercu@@u-bordeaux.fr> 
#' @useDynLib HIDeM

DYNidm.splines<-function(b,clustertype,partialH,epsa,epsb,epsd,nproc,maxiter,size_V,size_spline,noVar,bfix,
                         fix0,knots01,knots02,knots12,ctime,N,nknots01,nknots02,nknots12,
                         ve01,ve02,ve12,dimnva01,dimnva02,dimnva12,nvat01,nvat02,nvat12,
                         t0,t1,t2,t3,troncature,modelY,
                         dataLongi,dataSurv,
                         Nsample,BLUP,seed,timeVar,id,formLong,
                         outcome01,outcome02,
                         outcome12,NtimePoints,
                         p01,p02,p12,assoc,
                         dimp01,dimp02,dimp12,scale.X){
  

  

    npm<-size_V-sum(fix0)
    out<-list()
    length(out)<-Nsample
    
    if(partialH==T){
      partialH<-c(1:size_spline)
    }else{
      partialH<-NULL
    }
    
    if(modelY$method=="INLA"){
      # so far cannot do nproc > 1 as not enough memory
      dataY<-SamplingINLAidmpredY(timeVar=timeVar,
                                  truncated=troncature,
                                  formLong=formLong,
                                  dataSurv=dataSurv,
                                  dataLongi=dataLongi,
                                  id=id,
                                  t0=t0,t1=t1,t2=t2,t3=t3,
                                  assoc=assoc,
                                  ctime=ctime,
                                  modelY=modelY,
                                  seed=seed,
                                  BLUP=BLUP,
                                  scale.X=scale.X,
                                  Nsample=Nsample,
                                  outcome01=outcome01,
                                  outcome02=outcome02,
                                  outcome12=outcome12,
                                  NtimePoints=NtimePoints,
                                  N=N)
    }else{
      
      dataY<-SamplingJMidmpredY(timeVar=timeVar,
                                truncated=troncature,
                                formLong=formLong,
                                dataSurv=dataSurv,
                                dataLongi=dataLongi,
                                id=id,
                                t0=t0,t1=t1,t2=t2,t3=t3,
                                ctime=ctime,
                                assoc=assoc,
                                modelY=modelY,
                                seed=seed,
                                BLUP=BLUP,
                                scale.X=scale.X,
                                Nsample=Nsample,
                                outcome01=outcome01,
                                outcome02=outcome02,
                                outcome12=outcome12,
                                NtimePoints=NtimePoints,
                                N=N)
    }
    rm(modelY); gc()  

    
    for(k in c(1:Nsample)){
      print(paste0("Estimating illness-death model on sample ",k))
      
      
      y01k<-dataY[[k]]$y01k
      y02k<-dataY[[k]]$y02k
      y12k<-dataY[[k]]$y12k
      
     
      
      outk<- tryCatch({ marqLevAlg::mla(b=b,
                                            partialH=partialH,
                                            fn=gaussDYNidmlLikelihood,
                                            epsa=epsa,
                                            epsb=epsb,
                                            epsd=epsd,
                                            nproc=nproc,
                                            clustertype=clustertype,
                                            maxiter=maxiter,
                                            minimize=F,
                                            print.info = F,
                                            npm=npm,
                                            npar=size_V,
                                            bfix=bfix,
                                            fix=fix0,
                                            zi01=knots01,
                                            zi02=knots02,
                                            zi12=knots12,
                                            ctime=ctime,
                                            no=N,
                                            nz01=nknots01,
                                            nz02=nknots02,
                                            nz12=nknots12,
                                            ve01=ve01,
                                            ve02=ve02,
                                            ve12=ve12,
                                            dimnva01=dimnva01,
                                            dimnva02=dimnva02,
                                            dimnva12=dimnva12,
                                            nva01=nvat01,
                                            nva02=nvat02,
                                            nva12=nvat12,
                                            t0=t0,
                                            t1=t1,
                                            t2=t2,
                                            t3=t3,
                                            troncature=troncature,
                                            y01=y01k,
                                            y02=y02k,
                                            y12=y12k,
                                            p01=p01,
                                            p02=p02,
                                            p12=p12,
                                            dimp01=dimp01,
                                            dimp02=dimp02,
                                            dimp12=dimp12,
                                            Ntime=NtimePoints)

      }, error = function(e) {
        # Return NULL on error to skip this patient
        NULL
      })
      if(!is.null(outk)){
        if(outk$istop%in%c(1,3)){
          b<-outk$b
        }
      }
      out[[k]]<-outk
      
    }
    
  
 

  return(out)
  
}