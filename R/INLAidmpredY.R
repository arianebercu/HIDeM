### Code:
##' @title Calculate predictions for time-depend covariates using INLA
#' @importFrom foreach "%do%"
#' @importFrom foreach "%dopar%"
#' @importFrom Deriv "Deriv"
#' @importFrom INLA "inla.posterior.sample"
#' @useDynLib HIDeM
#' @author R: Ariane Bercu <ariane.bercu@@u-bordeaux.fr>  


INLAidmpredY<-function(timeVar,truncated,formLong,dataSurv,dataLongi,id,
                  t0,t1,t2,t3,assoc,
                  ctime,modelY,seed,BLUP,scale.X){


  # define timePoints of prediction : 

  set.seed(seed)
  
  idsubjects<-dataSurv[,colnames(dataSurv)%in%id]
  # keep adjustment value for fixed variables merge on ID
  
  terms_labels <- lapply(formLong,FUN=function(x){
    terms_labels<-attr(terms(x), "term.labels")
    idvar<-c(which(grepl(timeVar, terms_labels)),which(grepl(id, terms_labels)))
    idvar<-unique(idvar)
    return(terms_labels[-idvar])
  })
  terms_labels<-do.call(c,terms_labels)
  terms_labels<-unique(terms_labels)


  if(length(terms_labels)>0){
    dataAdjust<-dataLongi[,colnames(dataLongi)%in%c(id,terms_labels)]
    dataAdjust<-unique(dataAdjust)
    }
  
  timePointsdata<-do.call(rbind, lapply(c(1:length(idsubjects)),FUN=function(x){
    index<-which(dataSurv[,colnames(dataSurv)%in%id]==idsubjects[x])[1]
    max.int<-ifelse(ctime[index]%in%c(2:5),t2[index],t3[index])
    min.int<-t1[index]
  
    
    timePoints<-gauss_kronrod_points(lower.intdouble=min.int,
                                     upper.intdouble=max.int,
                                     end.time=t3[index],
                                     truncated=truncated,
                                     entry.time=t0[index])
    
    res<-data.frame(draw=x,index=idsubjects[x],timePoints=timePoints)
    colnames(res)<-c("draw",id,timeVar)
    if(length(terms_labels)>0){
      dataAdjust_i<-dataAdjust[dataAdjust[,colnames(dataAdjust)%in%id]==idsubjects[x],]
      dataAdjust_i<-unique(dataAdjust_i)
    res<-merge(x=res,y=dataAdjust_i,by=id,all.x=T)
    }
    
    return(res)}))
  
  
  ## augmentation of the data 
  
  draws <- timePointsdata[,colnames(timePointsdata)%in%c("draw",id)]
  draws<-unique(draws)
  
  # 1. replicate each subject's longitudinal rows once per draw
  dataLongi <- dataLongi[!duplicated(dataLongi[, c(id, timeVar)]), ] #erase duplicate in dataLongi
  dataLongi_draws <- merge(draws, dataLongi, by = id)   # keeps only ids that are in draws

  # attention keep all lines in both data set 
  dataLongi_augmented<-merge(timePointsdata,dataLongi_draws,by=c(id,"draw",timeVar,terms_labels),all.x=T,all.y=T)

  #
  rownames(dataLongi_augmented)<-NULL
  dataLongi_augmented<-dataLongi_augmented[order(
                                                 dataLongi_augmented[,colnames(dataLongi_augmented)%in%"draw"],
                                                 dataLongi_augmented[,colnames(dataLongi_augmented)%in%timeVar]),]
  
  Yall<-list()
  length(Yall)<-length(formLong)
  dataSurv<-dataSurv[order(dataSurv[,colnames(dataSurv)%in%id]),]
  
  NtimePoints<-ifelse(truncated==F,256,271)

  if(length(scale.X)==1){
  if(scale.X==T){
    tcenter<-min(t0)
    dataCenter<-data.frame(ID=idsubjects,time=tcenter)
    colnames(dataCenter)<-c(id,timeVar)
    if(length(terms_labels)>0){
      dataCenter<-merge(x=dataCenter,y=dataAdjust,by=id,all.x=T)
      
    }
  }
  }else{
    if(any(unlist(lapply(scale.X,FUN=is.logical))==T)){
    tcenter<-min(t0)
    dataCenter<-data.frame(ID=idsubjects,time=tcenter)
    colnames(dataCenter)<-c(id,timeVar)
    if(length(terms_labels)>0){
      dataCenter<-merge(x=dataCenter,y=dataAdjust,by=id,all.x=T)
      
    }
    }
    
  }
  # should center by median or mean ? 
  
  idtag<-"ID"
    
    for(indice in 1:length(formLong)){

      INLAmodel<-modelY$modelY[[indice]]
      
      # data structure
      ct <- INLAmodel$misc$configs$contents
      
      if(is.null(INLAmodel)){stop("The inla model for your marker could not be run, see above warnings.")}
      choiceY<-na.omit(unlist(assoc[[indice]]))
      

      if(BLUP==F){
        
        
        #samples seed=seed cannot do parallel estimation on it 
        SMP <- INLA::inla.posterior.sample(1, INLAmodel,seed=seed)
        
        res<-NULL
        key1 <- do.call(paste, c(dataLongi_augmented[,colnames(dataLongi_augmented)%in%c("draw",timeVar)], sep = "\r"))
        key2 <- do.call(paste, c(timePointsdata[,colnames(timePointsdata)%in%c("draw",timeVar)], sep = "\r"))
        # keep only indice we want: 
        # Collapse each row into a string
        
        # Find indices of rows from data1 that are in data2
        # while keeping order of key2
        indices <- match(key2, key1)
        
        if("value"%in% choiceY){
        
        Y<-as.matrix(make_XINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataLongi_augmented,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],idsubjects=idsubjects))
        Y<-Y[indices,]
        Outcome<-all.vars(terms(formLong[[indice]]))[1]
        PredYx<-cbind(timePointsdata,Outcome=Outcome,Y)
        if(length(scale.X)==1){
        if(scale.X==T){
          Ycenter<-make_XINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],,idsubjects=idsubjects)
          PredYx$Y<-(PredYx$Y-mean(Ycenter))/sd(Ycenter)
        }
        }else{
          if(is.logical(scale.X[[indice]])){
            if(scale.X[[indice]]==T){
              Ycenter<-make_XINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],,idsubjects=idsubjects)
              PredYx$Y<-(PredYx$Y-mean(Ycenter))/sd(Ycenter)
            }
          }else{
          PredYx$Y<-scale.X[[indice]](PredYx$Y)
          }
        }
        colnames(PredYx)[dim(PredYx)[2]]<-"Sample_1"
        res<-rbind(res,PredYx)
        }
        
        if("slope"%in% choiceY){
        dY<-as.matrix(make_dXINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataLongi_augmented,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],,idsubjects=idsubjects))
        dY<-dY[indices,]
        slopeOutcome<-paste0("slope_",Outcome)
        slopePredYx<-cbind(timePointsdata,Outcome=slopeOutcome,dY)
        if(length(scale.X)==1){
        if(scale.X==T){
          dYcenter<-make_dXINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],,idsubjects=idsubjects)
          slopePredYx$dY<-(slopePredYx$dY-mean(dYcenter))/sd(dYcenter)
        }
        }else{
          if(is.logical(scale.X[[indice]])){
            
            if(scale.X[[indice]]==T){
              dYcenter<-make_dXINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],idsubjects=idsubjects)
              slopePredYx$dY<-(slopePredYx$dY-mean(dYcenter))/sd(dYcenter)
            }
            
          }else{
          slopePredYx$dY<-scale.X[[indice]](slopePredYx$dY)
          }
        }
        colnames(slopePredYx)[dim(slopePredYx)[2]]<-"Sample_1"
        res<-rbind(res,slopePredYx)
        }
        
        if("RE"%in% choiceY){
          
        REY<-as.matrix(make_REXINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataLongi_augmented,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],idsubjects=idsubjects))
       REY<-REY[indices,]
       if(length(scale.X)==1){
       if(scale.X==T){
         REYcenter<-as.matrix(make_REXINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],idsubjects=idsubjects))
         REY<-do.call(cbind,lapply(c(1:dim(REY)[2]),FUN=function(x){
           (REY[,x]-mean(REYcenter[,x]))/sd(REYcenter[,x])
         }))
       }
       }else{
         if(is.logical(scale.X[[indice]])){
           
           if(scale.X[[indice]]==T){
             REYcenter<-as.matrix(make_REXINLA(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=SMP[[1]],idsubjects=idsubjects))
             REY<-do.call(cbind,lapply(c(1:dim(REY)[2]),FUN=function(x){
               (REY[,x]-mean(REYcenter[,x]))/sd(REYcenter[,x])
             }))
           }
           
         }else{
         REY<-scale.X[[indice]](REY)
         }
       }
       namesREY<-unlist(lapply(1:dim(REY)[2],FUN=function(x){
         rep(paste0("RE_",colnames(REY)[x],"_",Outcome),dim(REY)[1])
       }))
       dataREY<- do.call(rbind, replicate(dim(REY)[2], timePointsdata, simplify = FALSE))
       REPredYx<-cbind(dataREY,Outcome=namesREY,as.vector(REY))
       
       
       colnames(REPredYx)[dim(REPredYx)[2]]<-"Sample_1"
       res<-rbind(res,REPredYx)
        }
        
        Yall[[indice]]<- res
        
        
        
      }else{
        
        
        res<-NULL
        key1 <- do.call(paste, c(dataLongi_augmented[,colnames(dataLongi_augmented)%in%c("draw",timeVar)], sep = "\r"))
        key2 <- do.call(paste, c(timePointsdata[,colnames(timePointsdata)%in%c("draw",timeVar)], sep = "\r"))
        # keep only indice we want: 
        # Collapse each row into a string
        
        # Find indices of rows from data1 that are in data2
        # while keeping order of key2
        indices <- match(key2, key1)
        
        # xx<-(dataLongi_augmented[indices,colnames(dataLongi_augmented)%in%c("NUM_ID","draw","delay")])
        # xy<-(timePointsdata[,colnames(timePointsdata)%in%c("NUM_ID","draw","delay")])
        # 
        # id_diff<-lapply(c(1:dim(xx)),FUN=function(x){
        #   eval<-xx[x,]==xy[x,]
        #   if(any(eval==F)){return(F)}else{T}
        # })
        # id_diff<-unlist(id_diff)
        # 
        # id_diff_2<-lapply(which(id_diff==F),FUN=function(x){
        #   eval<-abs(xx[x,3]-xy[x,3])
        #   if(eval>0.0001){return(F)}else{T}
        # })
        # table(unlist(id_diff_2))
        # xx[which(id_diff==F)[3],]
        # xy[which(id_diff==F)[3],]
        # No differencies in delay 
        
     
        if("value"%in% choiceY){
          Y<-as.matrix(make_XINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataLongi_augmented,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects))
          Y<-Y[indices,,drop=F]
          Outcome<-all.vars(terms(formLong[[indice]]))[1]
          PredYx<-cbind(timePointsdata,Outcome=Outcome,Y)
          
          if(length(scale.X)==1){
          if(scale.X==T){
            Ycenter<-make_XINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects)
            PredYx$Y<-(PredYx$Y-mean(Ycenter))/sd(Ycenter)
          }
          }else{
            if(is.logical(scale.X[[indice]])){
              
              if(scale.X[[indice]]==T){
                Ycenter<-make_XINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects)
                PredYx$Y<-(PredYx$Y-mean(Ycenter))/sd(Ycenter)
              }
              
            }else{
            PredYx$Y<-scale.X[[indice]](PredYx$Y)
            }
          }
          colnames(PredYx)[dim(PredYx)[2]]<-"Sample_1"
          res<-rbind(res,PredYx)
        }
        
        if("slope"%in% choiceY){
        dY<-as.matrix(make_dXINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataLongi_augmented,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects))
        dY<-dY[indices,,drop=F]
        slopeOutcome<-paste0("slope_",Outcome)
        slopePredYx<-cbind(timePointsdata,Outcome=slopeOutcome,dY)
        
        if(length(scale.X)==1){
        if(scale.X==T){
          dYcenter<-make_dXINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects)
          slopePredYx$dY<-(slopePredYx$dY-mean(dYcenter))/sd(dYcenter)
        }
        }else{
          if(is.logical(scale.X[[indice]])){
            if(scale.X[[indice]]==T){
              dYcenter<-make_dXINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects)
              slopePredYx$dY<-(slopePredYx$dY-mean(dYcenter))/sd(dYcenter)
            }
          }else{
          slopePredYx$dY<-scale.X[[indice]](slopePredYx$dY)
          }
        }
        colnames(slopePredYx)[dim(slopePredYx)[2]]<-"Sample_1"
        res<-rbind(res,slopePredYx)
        }
        
        if("RE"%in% choiceY){
        REY<-as.matrix(make_REXINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataLongi_augmented,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects))
        REY<-REY[indices,,drop=F]
        
        if(length(scale.X)==1){
        if(scale.X==T){
          REYcenter<-as.matrix(make_REXINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects))
          REY<-do.call(cbind,lapply(c(1:dim(REY)[2]),FUN=function(x){
            (REY[,x]-mean(REYcenter[,x]))/sd(REYcenter[,x])
          }))
        }
        }else{
          if(is.logical(scale.X[[indice]])){
            if(scale.X[[indice]]==T){
              REYcenter<-as.matrix(make_REXINLA_BLUP(formula=formLong[[indice]], timeVar=timeVar, data=dataCenter,ct=ct,id=id,idtag=idtag,SMP=INLAmodel,idsubjects=idsubjects))
              REY<-do.call(cbind,lapply(c(1:dim(REY)[2]),FUN=function(x){
                (REY[,x]-mean(REYcenter[,x]))/sd(REYcenter[,x])
              }))
            }
          }else{
          REY<-scale.X[[indice]](REY)
          }
        }
        namesREY<-unlist(lapply(1:dim(REY)[2],FUN=function(x){
          rep(paste0("RE_",colnames(REY)[x],"_",Outcome),dim(REY)[1])
        }))
        dataREY<- do.call(rbind, replicate(dim(REY)[2], timePointsdata, simplify = FALSE))
        REPredYx<-cbind(dataREY,Outcome=namesREY,as.vector(REY))
        colnames(REPredYx)[dim(REPredYx)[2]]<-"Sample_1"
        res<-rbind(res,REPredYx)
        }
        
        Yall[[indice]]<- res
        
        
        
      }

      
  
      }

  Yall<-do.call(rbind,Yall)
  
  
  return(Yall[,colnames(Yall)%in%c("draw",id,timeVar,"Outcome","Sample_1")])
  

  
}


make_XINLA <- function(formula, timeVar, data, use_splines = FALSE, ct, id,idtag, SMP,idsubjects, ...) {
  
  n <- nrow(data)
  
  # Extract terms
  terms_labels <- attr(terms(formula), "term.labels")
  terms_fixed <- terms_labels[!grepl(id, terms_labels)]
  
  terms_RE <- terms_labels[grepl(id, terms_labels)][1]
  terms_RE <- gsub("\\|.*", "", terms_RE)
  terms_RE <- attr(terms(as.formula(paste("~", terms_RE))), "term.labels")
  
  # Handle intercepts
  if (paste0(idtag, "Intercept_L1") %in% ct$tag) terms_RE <- c("Intercept", terms_RE)
  if ("Intercept_L1" %in% ct$tag) terms_fixed <- c("Intercept", terms_fixed)
  
  # Precompute
  ct_start <- setNames(ct$start, ct$tag)
  latent <- SMP$latent
  id_values <- data[[id]]
  
  id_INLA<-SMP$.args$.parent.frame$dataSurv[[1]][[id]]
  id_index_INLA<-match(id_values,id_INLA)
  n_id <- length(id_INLA)
  
  # --- Fixed effects ---
  n_fixed <- length(terms_fixed)
  X <- matrix(NA_real_, nrow = n, ncol = n_fixed)
  B <- matrix(0, nrow = n, ncol = n_fixed)
  colnames(X) <- paste0(terms_fixed, "_L1")
  
  for (k in seq_along(terms_fixed)) {
    lab <- terms_fixed[k]
    tag <- paste0(gsub("[()]", "", lab), "_L1")
    
    if (lab == "Intercept") {
      X[, k] <- 1
    } else {
      expr <- if (grepl("\\(", lab)) str2lang(lab) else as.symbol(lab)
      X[, k] <- eval(expr, data)
    }
    
    if (!is.na(ct_start[tag])) {
      B[, k] <- latent[ct_start[tag]]
    }
  }
  
  # --- Random effects ---
  n_re <- length(terms_RE)
  X_RE <- matrix(NA_real_, nrow = n, ncol = n_re)
  B_RE <- matrix(0, nrow = n, ncol = n_re)
  colnames(X_RE) <- paste0(id, terms_RE, "_L1")
  
  for (k in seq_along(terms_RE)) {
    lab <- terms_RE[k]
    tag <- paste0(idtag, gsub("[()]", "", lab), "_L1")
    base_start <- ct_start[tag]
    if (is.na(base_start)) next
    
    # Design part
    if (lab == "Intercept") {
      X_RE[, k] <- 1
    } else {
      expr <- if (grepl("\\(", lab)) str2lang(lab) else as.symbol(lab)
      X_RE[, k] <- eval(expr, data)
    }
    
    # <- THIS WAS THE MISSING PART!
    j_offset <- (k - 1) * n_id
    start <- base_start + j_offset
    end <- start + n_id - 1
    
    latents_for_ids <- latent[start:end]
   # latents_for_ids<-latents_for_ids[id_index_INLA] # keep right ID order 
  #  id_to_latent <- setNames(latents_for_ids, id_levels)
    B_RE[, k] <- unname(id_to_latent[id_index_INLA])
  }
  
  # Combine
  Y <- rowSums(X * B) + rowSums(X_RE * B_RE)
  return(Y)
}

make_REXINLA <- function(formula, timeVar, data, use_splines = FALSE, ct, id,idtag, SMP,idsubjects, ...) {
  n <- nrow(data)
  
  # --- Extract random-effect terms ---
  terms_labels <- attr(terms(formula), "term.labels")
  terms_RE <- terms_labels[grepl(id, terms_labels)][1]
  terms_RE <- gsub("\\|.*", "", terms_RE)
  terms_RE <- attr(terms(as.formula(paste("~", terms_RE))), "term.labels")
  
  # Add intercept if present in ct
  if (paste0(idtag, "Intercept_L1") %in% ct$tag) {
    terms_RE <- c("Intercept", terms_RE)
  }
  
  # Precompute
  ct_start <- setNames(ct$start, ct$tag)
  latent <- SMP$latent
  id_values <- data[[id]]
  #id_levels <- unique(id_values)
  #id_index  <- match(id_values, id_levels)
  
  id_INLA<-SMP$.args$.parent.frame$dataSurv[[1]][[id]]
  id_index_INLA<-match(id_values,id_INLA)
  n_id <- length(id_INLA)
  
  # --- Allocate output ---
  n_re <- length(terms_RE)
  B_RE <- matrix(0, nrow = n, ncol = n_re)
  colnames(B_RE) <- terms_RE
  
  # --- Main loop (vectorized) ---
  for (k in seq_along(terms_RE)) {
    lab <- terms_RE[k]
    
    # Match correct ct tag
    base_tag <- if (grepl("\\(", lab)) {
      paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      paste0(idtag, lab, "_L1")
    }
    base_start <- ct_start[base_tag]
    if (is.na(base_start)) next
    
    # Account for offset (important!)
    j_offset <- (k - 1) * n_id
    start <- base_start + j_offset
    end <- start + n_id - 1
    
    # Latent values for each ID level
    latents_for_ids <- latent[start:end]
    #latents_for_ids<-latents_for_ids[id_index_INLA] # keep right ID order 
    
    # Map each data row to its corresponding latent
    #id_to_latent <- setNames(latents_for_ids, id_levels)
    B_RE[, k] <- unname(id_to_latent[id_index_INLA])
  }
  
  return(B_RE)
}

make_dXINLA<- function(formula, timeVar, data, use_splines = FALSE, ct, id,idtag,SMP,idsubjects, ...) {
  n <- nrow(data)
  
  # --- Extract fixed and random terms ---
  terms_labels <- attr(terms(formula), "term.labels")
  terms_fixed <- terms_labels[!grepl(id, terms_labels)]
  
  terms_RE <- terms_labels[grepl(id, terms_labels)][1]
  terms_RE <- gsub("\\|.*", "", terms_RE)
  terms_RE <- attr(terms(as.formula(paste("~", terms_RE))), "term.labels")
  
  # --- Precompute ---
  ct_start <- setNames(ct$start, ct$tag)
  latent <- SMP$latent
  id_values <- data[[id]]
  
  id_INLA<-SMP$.args$.parent.frame$dataSurv[[1]][[id]]
  id_index_INLA<-match(id_values,id_INLA)
  n_id <- length(id_INLA)
  
  # --- Fixed effects part ---
  n_fixed <- length(terms_fixed)
  X <- matrix(NA_real_, nrow = n, ncol = n_fixed)
  B <- matrix(0, nrow = n, ncol = n_fixed)
  colnames(X) <- paste0(terms_fixed, "_L1")
  
  for (k in seq_along(terms_fixed)) {
    lab <- terms_fixed[k]
    tag <- paste0(gsub("[()]", "", lab), "_L1")
    
    # Handle derivative wrt time
    
    if (lab == timeVar) {
      X[, k] <- 1
      if (!is.na(ct_start[tag])) B[, k] <- latent[ct_start[tag]]
      
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      expr <- str2lang(lab)
      dexpr <- Deriv::Deriv(expr, timeVar)
      X[, k] <- eval(dexpr, data)
      colnames(X)[k] <- paste0(gsub("[())]", "", lab), "_L1")
      if (!is.na(ct_start[tag])) B[, k] <- latent[ct_start[tag]]
    } else {
      # other fixed (not depending on time) -> derivative 0 (leave X as NA? original didn't handle else)
      # original only treated timeVar or function of time; keep behavior by leaving NA -> treat as 0 contribution
      X[, k] <- 0
      if (!is.na(ct_start[tag])) B[, k] <- latent[ct_start[tag]]
    }
    
  }
  
  # --- Random effects part ---
  n_re <- length(terms_RE)
  X_RE <- matrix(NA_real_, nrow = n, ncol = n_re)
  B_RE <- matrix(0, nrow = n, ncol = n_re)
  colnames(X_RE) <- paste0(id, terms_RE, "_L1")
  
  j_offset_base <- ifelse(paste0(id, "Intercept_L1") %in% ct$tag, 1, 0)
  
  for (k in seq_along(terms_RE)) {
    lab <- terms_RE[k]
    tag <- paste0(idtag, gsub("[()]", "", lab), "_L1")
    base_start <- ct_start[tag]
    if (is.na(base_start)) next
    
   
    if (lab == timeVar) {
      X_RE[, k] <- 1
      
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      expr <- str2lang(lab)
      dexpr <- Deriv::Deriv(expr, timeVar)
      X_RE[, k] <- eval(dexpr, data)
      colnames(X_RE)[k] <- paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      
      X_RE[, k] <- 0
    }
      
    
    # Offset logic identical to original
    j_offset <- (j_offset_base + (k - 1)) * n_id
    start <- base_start + j_offset
    end <- start + n_id - 1
    
    latents_for_ids <- latent[start:end]
    B_RE[, k] <- unname(id_to_latent[id_index_INLA])
  }
  
  # --- Combine fixed and random derivatives ---
  dY <- rowSums(X * B) + rowSums(X_RE * B_RE)
  return(dY)
}

make_XINLA_BLUP <- function(formula, timeVar, data, use_splines = FALSE, ct, id,idtag, SMP, idsubjects, ...) {
  

  n <- nrow(data)
  # --- parse terms ---
  terms_labels <- attr(terms(formula), "term.labels")
  terms_fixed <- terms_labels[!grepl(id, terms_labels)]
  terms_RE <- terms_labels[grepl(id, terms_labels)][1]
  terms_RE <- gsub("\\|.*", "", terms_RE)
  terms_RE <- attr(terms(as.formula(paste("~", terms_RE))), "term.labels")
  
  # intercept handling
  if (paste0(idtag, "Intercept_L1") %in% ct$tag) {
    terms_RE <- c("Intercept", terms_RE)
  }
  if ("Intercept_L1" %in% ct$tag) {
    terms_fixed <- c("Intercept", terms_fixed)
  }
  
  # --- prepare lookups ---
  # fixed summary modes by rowname
  sf <- SMP$summary.fixed
  fixed_mode <- if (!is.null(sf)) setNames(sf[, "mode"], rownames(sf)) else numeric(0)
  
  # random summary list names
  sr_names <- names(SMP$summary.random)
  sr_list <- SMP$summary.random
  
  id_values <- data[[id]]
  id_INLA<-SMP$.args$.parent.frame$dataSurv[[1]][[id]]
  id_index_INLA<-match(id_values,id_INLA)
  n_id <- length(id_INLA)
  
  # --- Fixed effects (design X and coefficient B) ---
  n_fixed <- length(terms_fixed)
  X <- matrix(NA_real_, nrow = n, ncol = n_fixed)
  B <- matrix(0, nrow = n, ncol = n_fixed)
  colnames(X) <- paste0(terms_fixed, "_L1")
  

  for (k in seq_along(terms_fixed)) {
    lab <- terms_fixed[k]
    tag <- paste0(gsub("[()]", "", lab), "_L1")
    
    if (lab == "Intercept") {
      X[, k] <- 1
    } else if (lab == timeVar) {
      # linear time
      expr <- if (grepl("\\(", lab)) str2lang(lab) else as.name(lab)
      X[, k] <- eval(expr, data)
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      expr <- str2lang(lab)
      X[, k] <- eval(expr, data)
      colnames(X)[k] <- paste0(gsub("[())]", "", lab), "_L1")
    } else {
      # other fixed terms (if any)
      X[, k] <- data[[lab]]
    }
    
    if (tag %in% names(fixed_mode)) {
      B[, k] <- fixed_mode[tag]
    }
  }
  
  # --- Random effects (B_RE) ---
  n_re <- length(terms_RE)
  X_RE <- matrix(NA_real_, nrow = n, ncol = n_re)
  B_RE <- matrix(0, nrow = n, ncol = n_re)
  colnames(X_RE) <- paste0(id, terms_RE, "_L1")

  for (k in seq_along(terms_RE)) {
    lab <- terms_RE[k]
    # form summary.random tag name exactly like original
    if (lab == "Intercept") {
      sr_tag <- paste0(idtag, lab, "_L1")
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      sr_tag <- paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      sr_tag <- paste0(idtag, lab, "_L1")
    }
    
    pos <- which(sr_names == sr_tag)
    if (length(pos) == 0) {
      # no random summary for that term -> leave zeros
      # still compute X_RE if needed
      if (lab == "Intercept") X_RE[, k] <- 1
      else if (lab == timeVar) X_RE[, k] <- eval(str2lang(lab), data)
      else if (grepl("\\(", lab) && grepl(timeVar, lab)) X_RE[, k] <- eval(str2lang(lab), data)
      next
    }
    
    # design column
    if (lab == "Intercept") {
      X_RE[, k] <- 1
    } else if (lab == timeVar) {
      X_RE[, k] <- eval(str2lang(lab), data)
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      X_RE[, k] <- eval(str2lang(lab), data)
      colnames(X_RE)[k] <- paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      X_RE[, k] <- data[[lab]]
    }
  
    # extract modes for each id (rows in the summary.random element)
    modes_vec <- sr_list[[pos]][((k-1)*n_id+1):(k*n_id), "mode" ]
    # names correspond to id_levels order only if sr was built that way; original code used idd order (unique(data[[id]]))
    # so we set names using id_levels to replicate original replication logic
    #names(modes_vec) <- id_levels
    B_RE[, k] <- unname(modes_vec[id_index_INLA])
  }
  

  #browser()
  # --- combine and return ---
  Y <- rowSums(X * B) + rowSums(X_RE * B_RE)
  return(Y)
}

make_REXINLA_BLUP <- function(formula, timeVar, data, use_splines = FALSE, ct, id,idtag, SMP, idsubjects, ...) {
  # --- parse random-effect terms ---
  n <- nrow(data)
  terms_labels <- attr(terms(formula), "term.labels")
  terms_RE <- terms_labels[grepl(id, terms_labels)][1]
  terms_RE <- gsub("\\|.*", "", terms_RE)
  terms_RE <- attr(terms(as.formula(paste("~", terms_RE))), "term.labels")
  
  # add intercept if present in ct$tag
  if (paste0(idtag, "Intercept_L1") %in% ct$tag)
    terms_RE <- c("Intercept", terms_RE)
  
  # --- precompute ID mapping ---
  id_values <- data[[id]]
  n <- nrow(data)
 
  id_INLA<-SMP$.args$.parent.frame$dataSurv[[1]][[id]]
  id_index_INLA<-match(id_values,id_INLA)
  n_id <- length(id_INLA)
  
  # --- prepare output matrix ---
  n_re <- length(terms_RE)
  B_RE <- matrix(0, nrow = n, ncol = n_re)
  names_RE <- character(n_re)
  
  # --- get list names once ---
  sr_names <- names(SMP$summary.random)
  sr_list  <- SMP$summary.random
  
  # --- main loop (vectorized per term) ---
  for (k in seq_along(terms_RE)) {
    lab <- terms_RE[k]
    
    # Build tag name for summary.random lookup
    if (lab == "Intercept") {
      sr_tag <- paste0(idtag, lab, "_L1")
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      sr_tag <- paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      sr_tag <- paste0(idtag, lab, "_L1")
    }
    
    pos <- which(sr_names == sr_tag)
    if (length(pos) == 0) next  # skip missing RE terms
    
    # Extract BLUP modes for each ID
    modes_vec <- sr_list[[pos]][((k-1)*n_id+1):(k*n_id), "mode"]
    
    # Vectorized mapping
    B_RE[, k] <- unname(modes_vec[id_index_INLA])
    
    names_RE[k] <- lab
  }
  
  colnames(B_RE) <- names_RE
  return(B_RE)
}
make_dXINLA_BLUP <- function(formula, timeVar, data, use_splines = FALSE, ct, id,idtag, SMP,idsubjects, ...) {
  n <- nrow(data)
  # parse terms
  terms_labels <- attr(terms(formula), "term.labels")
  terms_fixed <- terms_labels[!grepl(id, terms_labels)]
  terms_RE <- terms_labels[grepl(id, terms_labels)][1]
  terms_RE <- gsub("\\|.*", "", terms_RE)
  terms_RE <- attr(terms(as.formula(paste("~", terms_RE))), "term.labels")
  
  # precompute lookups
  sf <- SMP$summary.fixed
  fixed_mode <- if (!is.null(sf)) setNames(sf[, "mode"], rownames(sf)) else numeric(0)
  sr_names <- names(SMP$summary.random)
  sr_list  <- SMP$summary.random
  
  id_values <- data[[id]]
  id_INLA<-SMP$.args$.parent.frame$dataSurv[[1]][[id]]
  id_index_INLA<-match(id_values,id_INLA)
  
  n_id <- length(id_INLA)
  
  # --- Fixed effects derivative (X and B) ---
  n_fixed <- length(terms_fixed)
  X <- matrix(NA_real_, nrow = n, ncol = n_fixed)
  B <- matrix(0, nrow = n, ncol = n_fixed)
  colnames(X) <- paste0(terms_fixed, "_L1")
  
  for (k in seq_along(terms_fixed)) {
    lab <- terms_fixed[k]
    tag <- paste0(gsub("[()]", "", lab), "_L1")
    
    
    if (lab == timeVar) {
      # derivative of linear time is 1
      X[, k] <- 1
      if (tag %in% names(fixed_mode)) B[, k] <- fixed_mode[tag]
      
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      # derivative of function of time
      expr <- str2lang(lab)
      dexpr <- Deriv::Deriv(expr, timeVar)
      X[, k] <- eval(dexpr, envir = data)
      colnames(X)[k] <- paste0(gsub("[())]", "", lab), "_L1")
      if (tag %in% names(fixed_mode)) B[, k] <- fixed_mode[tag]
      
    } else {
      # other fixed (not depending on time) -> derivative 0 (leave X as NA? original didn't handle else)
      # original only treated timeVar or function of time; keep behavior by leaving NA -> treat as 0 contribution
      X[, k] <- 0
      if (tag %in% names(fixed_mode)) B[, k] <- fixed_mode[tag]
    }
  }
  
  # --- Random effects derivative (X_RE and B_RE) ---
  n_re <- length(terms_RE)
  X_RE <- matrix(NA_real_, nrow = n, ncol = n_re)
  B_RE <- matrix(0, nrow = n, ncol = n_re)
  colnames(X_RE) <- paste0(id, terms_RE, "_L1")
  
  for (k in seq_along(terms_RE)) {
    lab <- terms_RE[k]
    
    # build summary.random tag exactly as original
    if (lab == "Intercept") {
      sr_tag <- paste0(idtag, lab, "_L1")
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      sr_tag <- paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      sr_tag <- paste0(idtag, lab, "_L1")
    }
    
    pos <- which(sr_names == sr_tag)
    if (length(pos) == 0) {
      # no summary.random for term -> X_RE maybe computed, B_RE remains zero
      if (lab == "Intercept") X_RE[, k] <- 0
      else if (lab == timeVar) X_RE[, k] <- 1
      else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
        expr <- str2lang(lab)
        dexpr <- Deriv::Deriv(expr, timeVar)
        X_RE[, k] <- eval(dexpr, envir = data)
      } else X_RE[, k] <- 0
      next
    }
    
    # design derivative
    if (lab == "Intercept") {
      X_RE[, k] <- 0
    } else if (lab == timeVar) {
      X_RE[, k] <- 1
    } else if (grepl("\\(", lab) && grepl(timeVar, lab)) {
      expr <- str2lang(lab)
      dexpr <- Deriv::Deriv(expr, timeVar)
      X_RE[, k] <- eval(dexpr, envir = data)
      colnames(X_RE)[k] <- paste0(idtag, gsub("[())]", "", lab), "_L1")
    } else {
      X_RE[, k] <- 0
    }
    
    # extract BLUP modes for each id (the sr_list[[pos]] rows correspond to ids in original order)
    modes_vec <- sr_list[[pos]][((k-1)*n_id+1):(k*n_id), "mode"]
    B_RE[, k] <- unname(modes_vec[id_index_INLA])
  }
  
  # combine
  dY <- rowSums(X * B) + rowSums(X_RE * B_RE)
  return(dY)
}





SamplingINLAidmpredY <- function(timeVar,truncated,formLong,dataSurv,dataLongi,id,
                                 t0,t1,t2,t3,assoc,
                                 ctime,modelY,seed,BLUP,scale.X,Nsample,
                                 outcome01,outcome02,outcome12,NtimePoints,N) {
         # chargé localement
  

  out <- vector("list", Nsample)
  for (idsample in seq_len(Nsample)) {
    

    dataY<-INLAidmpredY(timeVar=timeVar,
                        truncated=truncated,
                        formLong=formLong,
                        dataSurv=dataSurv,
                        dataLongi=dataLongi,
                        id=id,
                        t0=t0,t1=t1,t2=t2,t3=t3,
                        assoc=assoc,
                        ctime=ctime,
                        modelY=modelY,
                        seed=seed+idsample,
                        BLUP=BLUP,
                        scale.X=scale.X)
    
    
    for( m in unique(c(outcome01,outcome02,outcome12))){
      subdata<-dataY[dataY$Outcome==m,]
      x<-table(subdata[,colnames(subdata)%in%id])
      if(any(x<NtimePoints)){stop("Prediction of marker ",m," could not be perform for each quadrature points, try Ypredmethod equi")}
      
    }
    

    dataY$Outcome<-as.character(dataY$Outcome)
    # attention if NtimePoints equidbistant with INLA then NtimePoints takes 
    # need ID to be numeric -- then 
    #dataY[,colnames(dataY)%in%id]<-as.numeric(dataY[,colnames(dataY)%in%id])
    # to keep tracks of time order for each individual 
    dataY$order<-as.numeric(ave(dataY[,colnames(dataY)%in%"draw"], cumsum(c(TRUE, diff(dataY[,colnames(dataY)%in%"draw"]) != 0)), FUN = seq_along))
    

    if(length(outcome01)>=1){
      y01k<-dataY[dataY$Outcome%in%outcome01,]
      # order  by individual and timeline 
      y01k<-y01k[order(y01k[,colnames(y01k)%in%id],y01k$order),"Sample_1"]
      
      
    }else{
      y01k<-rep(0,N*NtimePoints)
    }
    
    if(length(outcome02)>=1){
      y02k<-dataY[dataY$Outcome%in%outcome02,]
      # order  by individual and timeline 
      y02k<-y02k[order(y02k[,colnames(y02k)%in%id],y02k$order),"Sample_1"]
      
    }else{
      y02k<-rep(0,N*NtimePoints)
    }
    
    if(length(outcome12)>=1){
      y12k<-dataY[dataY$Outcome%in%outcome12,]
      # order  by individual and timeline 
      y12k<-y12k[order(y12k[,colnames(y12k)%in%id],y12k$order),"Sample_1"]
      
    }else{
      y12k<-rep(0,N*NtimePoints)
    }
    # ... construction de y01k, y02k, y12k comme dans ton code ...
    out[[idsample]] <- list(y01k = y01k, y02k = y02k, y12k = y12k)
    rm(dataY, y01k, y02k, y12k); gc()
  }
  return(out)
}
