############################################################################################
## package 'secr'
## regionN.R
## population size in an arbitrary region
## adjusted by Heather Gaya from code available on github to deal with site-level regions 
##################
## for gradient of E.N wrt density betas
betaEN <- function (betaD, object, regionmask, group, session) {
  ## regionmask is a mask (no need for spacing)
  ## assume single session
  ## indx identifies beta parameters for density D
  object$fit$par[indx] <- betaD
  region.N.secr_fixed(object, regionmask, spacing = NULL, session = session,
           group = group, se.N = FALSE, keep.region = FALSE,
           pooled.RN = FALSE)
}

## for gradient of R.N wrt all betas
betaRN <- function (beta, object, regionmask) {
  ## regionmask is a mask (no need for spacing)
  ## assume single session
  ## n, cellsize, sessnum global
  object$fit$par <- beta
  D <- predictD(object, regionmask, group, session, parameter = 'D')
  noneuc <- predictD(object, regionmask, group, session, parameter = 'noneuc')
  n + sumDpdot (object, sessnum, regionmask, D, noneuc, cellsize,
                constant = FALSE, oneminus = TRUE, pooled = pooled.RN, ncores = ncores)[1]
}
getcellsize <- function (mask) {
  if (inherits(mask, 'linearmask'))
    cell <- attr(mask, 'spacing') / 1000  ## per km
  else
    cell <- attr(mask, 'area')            ## per ha
  if (is.null(cell))
    stop ("mask lacks valid cell size (area or spacing)")
  cell
}
complete.beta <- function (object) {
  fb <- object$details$fixedbeta
  # modified 2022-04-02 for consistency with ipsecr
  beta <- if (inherits(object, 'secr')) object$fit$par else object$beta
  if (!is.null(fb)) {
    nbeta <- length(fb)
    fb[is.na(fb)] <- beta
    beta <- fb
  }
  beta
}
group.levels <- function (capthist, groups, sep='.') {
  # 2016-06-05 use also for trap strata
  if (inherits(capthist, 'list')) {
    temp <- lapply(capthist, group.levels, groups, sep)
    sort(unique(unlist(temp)))  ## vector of global levels
  }
  else {
    if (is.null(groups)) 0
    else {
      if (!all(groups %in% names(covariates(capthist))))
        stop ("one or more grouping variables is missing ",
              "from covariates")
      temp <- as.data.frame(covariates(capthist)[,groups])
      # omit null combinations, sort as with default of factor levels
      sort(levels(interaction(temp, drop=T, sep=sep)))
    }
  }
}
complete.beta.vcv <- function (object) {
  fb <- object$details$fixedbeta
  if (!is.null(fb)) {
    nbeta <- length(fb)
    beta.vcv <- matrix(NA, nrow = nbeta, ncol = nbeta)
    beta.vcv[is.na(fb[row(beta.vcv)]) & is.na(fb[col(beta.vcv)])] <- object$beta.vcv
  }
  else {
    beta.vcv <- object$beta.vcv
  }
  beta.vcv
}

####----------------------------------------------------------
region.N.secr_fixed <- function (object, region = NULL, spacing = NULL, session = NULL,
                           group = NULL, se.N = TRUE, alpha = 0.05, loginterval = TRUE,
                           keep.region = FALSE, nlowerbound = TRUE, RN.method = 'poisson',
                           pooled.RN = FALSE, ncores = NULL, ...) {
  
  ## Notes
  ## se.N = FALSE returns scalar N
  ###########################################################
  
  ###########################################################
  
  ###########################################################
  if (is.null(region)) {
    region <- object$mask  # using original mask as region
  }
  
  if (!all(session %in% session(object$capthist)))
    stop ("session incompatible with object ")
  
  if (is.null(group))
    group <- 1
  
  if (is.null(session))
    session <- session(object$capthist)
  
  if (!ms(object))
    pooled.RN <- FALSE
  
  ####################################################################
  ## if N requested for multiple sessions,
  ## call region.N recursively for each session
  nsess <- length(session)
  details <- object$details
  
  
  ####################################################################
  ## otherwise, this is a non-recursive call for one session...
    if (ms(object$mask))
      mask <- object$mask[[session]]
    masktype <- if (inherits(mask, "linearmask")) "linearmask" else "mask"
    
    ########################################################
    ## if necessary, convert vector region to raster
    if (inherits(region, 'mask')) {
      ## includes linearmask
      if (ms(region))
        regionmask <- region[[session]]
      else
        regionmask <- region
    }
  
    #######################################################
    cellsize <- getcellsize(regionmask)    ## bug fixed 2022-10-08
    regionsize <- nrow(regionmask) * cellsize
    
    getgrpnum <- function (capthist, groups) {
      if (is.null(groups))
        rep(1, nrow(capthist))
      else
        match(group.factor(capthist, groups), group.levels(capthist, groups))
    }
    ngrp <- function(x) sum(getgrpnum(x, object$groups) == group)
    if (ms(object)) {
        n <- ngrp(object$capthist[[session]])
    }
    
    sessnum <- match (session, session(object$capthist))
    
    #### need to define function predictD
    predictD <- function (object, regionmask, group, session,
                          se.D = FALSE, cl.D = FALSE, alpha = 0.05, parameter = c('D','noneuc')) {
      ## For one session and group at a time
      ## not exported; used also by region.N()
      #parameter <- match.arg(parameter)
      parameter <- 'D'
      ## return all-1's if not relevant
      #if ((parameter == 'noneuc') & !('noneuc' %in% getuserdistnames(object$details$userdist)))
      #  return(rep(1, nrow(regionmask)))
      sessionlevels <- session(object$capthist)
      grouplevels <- group.levels(object$capthist,object$groups)
      if (is.null(session))
        session <- sessionlevels[1]
      if (is.null(group))
        group <- grouplevels[1]
      if (is.null(regionmask))
        regionmask <- object$mask
      if (ms(regionmask))
        regionmask <- regionmask[[session]]
      ## line commented out 2014-09-20
      ## group <- match (group, grouplevels)   ## numeric
      
      ## must use mean and SD for scaling from original mask(s)
      ## this is a list for ms masks
      if (ms(object))
        meanSD <- attr(object$mask[[session]], 'meanSD')
      
      ## 2011-11-08 allow for 'mashing'
      if (ms(object))  {
        n.mash <- attr (object$capthist[[session]], 'n.mash')
        n.clust <- length(n.mash)
      }
      
      ## 2012-07-24 allow for unmash model fit
      unmash <- object$details$unmash
      if (is.null(unmash))
        unmash <- FALSE
      if (is.null(n.mash) | unmash)
        n.clust <- 1
      
      ## no density model (conditional likelihood fit)
      if (!is.null(object$CL) && object$CL && parameter == 'D') {    ## implies is.null(object$model$D)
        temp <- derived(object, se.D = (se.D | cl.D)) ## inefficient as repeats for each sess
        if (!is.data.frame(temp))
          temp <- temp[[session]]
        D <- temp['D', 'estimate'] / n.clust
        if (se.D) {
          attr(D, 'SE') <- temp['D', 'SE'] / n.clust
        }
        if (cl.D) {
          z <- abs(qnorm(1-alpha/2))
          attr(D, 'lcl') <- temp['D', 'lcl'] / n.clust
          attr(D, 'ucl') <- temp['D', 'lcl'] / n.clust
        }
        return (D)
      }
      
      ## user-defined density model
      else if (FALSE & (parameter == 'D')) {
        designD <- object$details$userDfn
        if (!is.function(designD))
          stop ("details$userDfn must be a function")
        if (se.D | cl.D)
          warning ("SE and confidence intervals may be unavailable with userDfn")
        if (n.clust>1)
          warning ("no adjustment for mashing when using userDfn")
        ## getD is in functions.R
        ## does not use link$D when calling user function userDfn
        D <- getD (designD, object$fit$par, regionmask, object$parindx,
                   object$link$D, object$fixed, grouplevels, sessionlevels,
                   'D')
        ###########################################
        ## 2022-05-24 temp fix for unresolved issue
        ## return(D[,group,session])
        return(D[,group+1,session])
        ###########################################
      }
      ## linear density model on link scale
      else {
        
        newdata <- D.designdata (regionmask, object$model[[parameter]],
                                 grouplevels, sessionlevels, sessioncov = object$sessioncov,
                                 meanSD = meanSD)
        dimD <- attr(newdata, "dimD")
        ## if newdata has more than one group or session...
        if (prod(dimD[2:3]) > 1) {
          ## select a single group
          # block 2017-02-15
          # groupOK <- (group == grouplevels) | (dimD[2]==1)
          # select by group number 2017-02-15
          groupOK <- (group == (1:length(grouplevels))) | (dimD[2]==1)
          groupOK <- rep(rep(groupOK, each = dimD[1]), dimD[3])
          ## select a single session
          sessionOK <- if (is.character(session))
            session == sessionlevels
          else
            session == 1:dimD[3]
          sessionOK <- rep(sessionOK, each = prod(dimD[1:2]))
          newdata <- newdata[sessionOK & groupOK,]
        }
        #print(session)
        class(newdata) <- c('mask', 'data.frame')
        attr (newdata, 'area') <- attr(regionmask, 'area')
        
        
        beta <- complete.beta(object)
        beta.vcv <- complete.beta.vcv(object)
        #############################################
        
        indx <<- object$parindx[[parameter]]
        betaD <<- beta[indx]
        if (object$model[[parameter]] == ~1) {
          D <- untransform(betaD, object$link[[parameter]])
          D <- max(D,0) / n.clust
          return ( rep(D, nrow(regionmask) ))
        }
        else {
          vars <- all.vars(object$model[[parameter]])
          if (any(!(vars %in% names(newdata))))
            stop ("one or more model covariates not found")
          newdata <- as.data.frame(newdata)
          if (is.null(object$details[['f']]) || parameter != 'D') {
            #mat <- general.model.matrix(
            #  object$model[[parameter]], 
            #  data = newdata, 
            #  gamsmth = object$smoothsetup[[parameter]], 
            #  contrasts = object$details$contrasts)
            myindx <- ifelse(newdata$site[1] == "WEBB", 11, 
                             ifelse(newdata$site[1] == "STEPHD", 10, 
                                    ifelse(newdata$site[1] == "SRS", 9, 
                                           ifelse(newdata$site[1] == "MRSHWD", 8,
                                                  ifelse(newdata$site[1] == "LNGCN", 7,
                                                         ifelse(newdata$site[1] == "LIBHILL", 6,
                                                                ifelse(newdata$site[1] == "FTJACK", 5,
                                                                       ifelse(newdata$site[1] == "ENOREE", 4,
                                                                              ifelse(newdata$site[1] == "CAROSH", 3, 1)))))))))
            myinds <<- unique(c(1,3,2, myindx+1))
            if(session == '2019') myinds <<- c(unique(c(1,2, myindx+1)))
            if(newdata$site[i] != "ACEBASIN"){newdata[,"site"] <- 1}
            if(newdata$site[i] == "ACEBASIN"){newdata <- newdata[,1:3]} #remove site
            if(session == '2020') newdata$session <- 1
            if(session == '2019') rm_ses <- which(names(newdata) == 'session')
            #print(head(newdata))
            if(session == '2019') newdata <- newdata[,-rm_ses]
            print(myinds)
            mat <- as.matrix(newdata)
            #print(head(mat))
            #Yp <- mat %*% beta[myinds]
            #mat <- model.matrix()
            lpred <- as.numeric(mat %*% betaD[myinds])   ## 2018-04-29 drop matrix class, dim attribute
            
            untransform <- function (beta, link) {
              switch (link,
                      identity = beta,
                      i1000 = beta / 1000,
                      log = exp(beta),
                      neglog = -exp(beta),
                      logit = invlogit(beta),
                      odds = invodds(beta),
                      sin = invsine(beta),
                      do.call(paste0('inv',link), list(beta))
              )
            }
            
            se.untransform <- function (beta, sebeta, link) {
              # Approximate translation of SE to untransformed scale
              # Delta method cf Lebreton et al 1992 p 77
              switch (link,
                      identity = sebeta,
                      i1000 = sebeta / 1000,
                      log = exp(beta) * sqrt(exp(sebeta^2)-1),
                      neglog = exp(beta) * sqrt(exp(sebeta^2)-1),
                      logit = invlogit(beta) * (1-invlogit(beta)) * sebeta,
                      sin = NA,                ####!!!!
                      do.call(paste0('se.inv', link), list(beta=beta, sebeta=sebeta))
              )
            }
            temp <- untransform(lpred, object$link[[parameter]])
            temp <- pmax(temp, 0) / n.clust
            
            if (se.D | cl.D) {
              vcv <- beta.vcv [myinds,myinds]
              selpred <- sapply(1:nrow(mat), function(i)
                mat[i,, drop=F] %*% vcv %*% t(mat[i,, drop=F]))^0.5
              if (se.D) {
                attr(temp, 'SE') <- se.untransform (lpred, selpred, object$link[[parameter]]) / n.clust
                attr(temp, 'SE')[temp<=0] <- NA
              }
              if (cl.D) {
                z <- abs(qnorm(1-alpha/2))
                attr(temp, 'lcl') <- untransform (lpred - z * selpred, object$link[[parameter]]) / n.clust
                attr(temp, 'ucl') <- untransform (lpred + z * selpred, object$link[[parameter]]) / n.clust
                attr(temp, 'lcl')[temp<=0] <- NA
                attr(temp, 'ucl')[temp<=0] <- NA
              }
            }
          }
          else {
            f <- object$details[['f']]
            lpred <- f(newdata[, vars[1]], beta[indx])
            temp <- untransform(lpred, object$link[[parameter]])
            temp <- pmax(temp, 0) / n.clust
            if (se.D | cl.D) {
              warning("se.D and cl.D not available for user-specified density function")
            }
          }
          return (temp)
        }
      }
    }
    #######################################################
    ## for conditional likelihood fit,
    if (object$CL) {
      temp <- derived(object, se.D = se.N) ## inefficient as repeats for each sess
      if (!is.data.frame(temp))
        temp <- temp[[session]]
      D <- temp['D', 'estimate']
      seD <- temp['D', 'SE.estimate']
      EN <- D * regionsize
      if (!se.N) return (EN)    ## and stop here
      seEN <- seD * regionsize
    }
    
    #######################################################
    ## for full likelihood fit...
    else {
      if (is.null(object$model$D) | is.null(object$link$D))
        stop ("model or link function not found in object")
      
      if ((object$model$D == ~1) && !userD(object)) {
        predicted <- predict(object)
        if (!is.data.frame(predicted))
          predicted <- predicted[[1]]
        D <- predicted['D','estimate']
        seD <- predicted['D', 'SE.estimate']
        
        EN <- D * regionsize
        if (!se.N) return (EN)    ## and stop here
        seEN <- seD * regionsize
      }
      else {
        #print("I got to here (error checking)")
        D <- predictD (object, regionmask, group, session, parameter = 'D')
        EN <- sum(D) * cellsize #estimate up to here is correct, it seems
        
        testy_fun <- function(){
          D_t <- predictD(object, regionmask, group, session, parameter = 'D')
          return(sum(D_t)*cellsize)
        }
        ## also want D_100km 
        D_100km <- EN/(length(D)*25*10^-4) 
        if (!se.N) return (EN)    ## and stop here
        indx <- object$parindx$D
        use_inds <- myinds
        length(betaD)
        length(indx)
        dENdphi <- nlme::fdHess(object$fit$par,
                                 betaEN, object = object, region = regionmask, group = group,
                                 session = session)$gradient
        beta.vcv <- object$beta.vcv #[use_inds,use_inds]
        seEN <<- ((dENdphi %*% beta.vcv %*% dENdphi)^0.5)
        D_se <<- seEN/(regionsize*10^-4)
        
        
      }
    }
    
    #######################################################################
    ## realised N
    ## only makes sense for individual detectors (not unmarked or presence)
    ## assume if we have got this far that SE is required
    # 
    # .localstuff <- new.env()
    # 
    # ## .localstuff$packageType <- ' pre-release'
    # .localstuff$packageType <- ''
    # 
    # .localstuff$validdetectors <- c('single','multi','proximity','count', 
    #                                 'polygonX', 'transectX', 'signal', 'polygon', 'transect', 
    #                                 'capped', 'null','null','null','null', 'telemetry', 'signalnoise')
    # .localstuff$simpledetectors <- c('single','multi','proximity','count', 'capped')
    # .localstuff$individualdetectors <- c('single','multi','proximity','count',
    #                                      'polygonX', 'transectX', 'signal', 'signalnoise', 'polygon', 'transect',
    #                                      'telemetry', 'capped')
    # .localstuff$pointdetectors <- c('single','multi','proximity','count',
    #                                 'signal', 'signalnoise', 'unmarked','presence','capped')
    # .localstuff$polydetectors <- c('polygon','transect','polygonX','transectX')
    # .localstuff$exclusivedetectors <- c('single','multi','polygonX','transectX')
    # .localstuff$countdetectors <- c('count','polygon','transect','unmarked','telemetry')
    # .localstuff$iter <- 0   ## counter 1
    # .localstuff$iter2 <- 0  ## counter 2
    # .localstuff$detectionfunctions <-
    #   c('halfnormal',
    #     'hazard rate',
    #     'exponential',
    #     'compound halfnormal',
    #     'uniform',
    #     'w exponential',
    #     'annular normal',
    #     'cumulative lognormal',
    #     'cumulative gamma',
    #     'binary signal strength',
    #     'signal strength',
    #     'signal strength spherical',
    #     'signal-noise',
    #     'signal-noise spherical',
    #     'hazard halfnormal',
    #     'hazard hazard rate',
    #     'hazard exponential',
    #     'hazard annular normal',
    #     'hazard cumulative gamma',
    #     'hazard variable power',
    #     'hazard pixelar')
    # 
    # .localstuff$DFN <- c('HN', 'HR', 'EX', 'CHN', 'UN', 'WEX', 'ANN', 'CLN', 'CG',
    #                      'BSS', 'SS', 'SSS', 'SN', 'SNS',
    #                      'HHN', 'HHR', 'HEX', 'HAN', 'HCG', 'HVP','HPX')
    # 
    # .localstuff$learnedresponses <- c('b', 'bk', 'B', 'k', 'Bk') ## Bk added 2020-02-26
    # 
    # if (ms(object)) {
    #   det <- detector(traps(object$capthist)[[session]])
    # }
    # else {
    #   det <- detector(traps(object$capthist))
    # }
    # if (all(det %in% .localstuff$individualdetectors)) {
    #   noneuc <- predictD (object, regionmask, group, session, parameter = 'noneuc')
    #   RN.method <- tolower(RN.method)
    #   if (RN.method %in% c('mspe', 'poisson')) {
    #     notdetected <- sumDpdot (object, sessnum, regionmask, D, noneuc,
    #                              cellsize, constant = FALSE, oneminus = TRUE, pooled = pooled.RN, ncores = ncores)[1]
    #     RN <- n + notdetected
    #     if (RN.method == 'mspe') {
    #       ## evaluate gradient of RN wrt betas at MLE
    #       dNdbeta <- nlme::fdHess (object$fit$par, betaRN, object = object,
    #                                region = regionmask)$gradient
    #       ## compute variance from gradient & vcv
    #       pdotvar <- dNdbeta %*% object$beta.vcv %*% dNdbeta
    #       seRN <- (notdetected + pdotvar)^0.5
    #     }
    #     else if (RN.method == 'poisson') {
    #       seRN <- (seEN^2 - EN)^0.5
    #     }
    #   }
    #   ## RN.method = 'EN'
    #   else {
    #     RN <- EN
    #     seRN <- (seEN^2 - EN)^0.5
    #   }
    # }
    #else { RN <- NA; seRN <- NA }
    RN <- NA; seRN <- NA
    #######################################################################
    add.cl <- function (df, alpha, loginterval, lowerbound = 0) {
      
      ## add lognormal or standard Wald intervals to dataframe with columns
      ## 'estimate' and 'SE.estimate'
      ## lowerbound added 2011-07-15
      z <- abs(qnorm(1-alpha/2))
      if (loginterval) {
        delta <- df$estimate - lowerbound
        df$lcl <- delta / exp(z * sqrt(log(1 + (df$SE.estimate /
                                                  delta)^2))) + lowerbound
        df$ucl <- delta * exp(z * sqrt(log(1 + (df$SE.estimate /
                                                  delta)^2))) + lowerbound
      }
      else {
        df$lcl <- pmax(lowerbound, df$estimate - z * df$SE.estimate)
        df$ucl <- df$estimate + z * df$SE.estimate
      }
      df
    }
    temp <- data.frame(
      row.names = c('E.N','D_100km'),
      estimate = c(EN,D_100km),
      SE.estimate = c(seEN,D_se))
    ## lower bound added 2011-07-15
    ## vector (0,n) means apply to R.N not E.N
    if (nlowerbound)
      temp <- add.cl (temp, alpha, loginterval, c(0, 0)) #had to change to 0, since second is D not RN
    else
      temp <- add.cl (temp, alpha, loginterval, c(0, 0))
    
    temp$n <- rep(n, nrow(temp))
    #attr(temp, 'regionsize') <- masksize(region) 
    #attr(temp, 'region') <- if (keep.region) region else NULL
    
    
    return(temp)
}
