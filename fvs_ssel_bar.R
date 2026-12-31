fvs_ssel_bar <- function(W, X, s, y, group_sel, group_out,
                     lambda,ridge_lambda,nlambda=200,
                     lambda.min=1e-4,log.lambda=TRUE,
                     ridge_eps=1e-4,eps=1e-6,inner_eps=1e-6,
                     max_iter=10000,group_multiplier=NULL,
                     init_params=NULL,
                     c_del=1e-5, c=0.05, a_ls=1e-4, method=2){
  # Main function for the stabilized BAR procedure
  # Parameters are as follows:
  # W - The design matrix for selection equation, without intercept
  # X - The design matrix for outcome equation, without intercept
  # s - I(s* > 0), the vector of 1s and 0s for whether the outcome has been observed or not
  # y - The outcome (with missing outcomes labelled as NA)
  # group_sel - Group labels for each variable in W, variables with group label 0 will be unpenalized
  # group_out - Group labels for each variable in X, variables with group label 0 will be unpenalized
  # lambda - Grid of lambda to search, if unspecified will construct a grid using other parameters
  # ridge_lambda - Value of lambda for the ridge initializer
  # nlambda - Number of lambda values in grid to contsruct, if lambda grid is unspecified
  # lambda.min - Minimum lambda of grid relative to lambda.max (which is computed via the gradient rule), if lambda grid is unspecified
  # log.lambda - If FALSE, constructs lambda grid on a linear scale, if TRUE constructs lambda grid on a logarithmic scale
  # ridge_eps - Tolerance for the ridge initializer
  # eps - Tolerance for the outer loop
  # max_iter - Maximum number of outer iterations
  # group_multiplier - Vector of group weights (each index corresponding to a group), set to sqrt(groupsize) if unspecified
  # init_params - Initial parameters for the ridge part, set to MLE if unspecified
  # c_del - Parameter for delta^2 adjustment to weights, del = c_del/sqrt(nrow(X))
  # c - Parameter for threshold, which is set to c*sqrt(log(nrow(X))/nrow(X))
  # a_ls - Armjo line search parameter
  # method - Now-defunct parameter that has not been updated, 2 is the default and it should not be changed (and will result in errors if it is)
  
  require(sampleSelection)
  
  if(missing(group_sel)){
    if(missing(group_out)){
      group_sel <- 1:ncol(W)
      group_out <- (ncol(W)+1):(ncol(W)+ncol(X))
    } else{
      group_sel <- (max(group_out)+1):(max(group_out)+ncol(W))
    }
    
  }
  if(missing(group_out)){
    if(missing(group_sel)){
      group_sel <- 1:ncol(W)
      group_out <- (ncol(W)+1):(ncol(W)+ncol(X))
    } else{
      group_out <- (max(group_sel)+1):(max(group_sel)+ncol(X))
    }
  }
  
  group <- c(0,group_sel,0,group_out,0,0)
  pS <- ncol(W) + 1
  pO <- ncol(X) + 1
  
  if(is.null(colnames(W))) colnames(W) <- paste("W",1:ncol(W),sep='')
  if(is.null(colnames(X))) colnames(X) <- paste("X",1:ncol(X),sep='')
  
  if(missing(group_multiplier)){
    group_mult = rep(1,max(group))
    for(j in 1:max(group)){
      group_mult[j] <- sqrt(sum(group==j))
    }
  } else{
    group_mult = group_multiplier
  }
  
  if(is.null(init_params)){
    Wfit <- W; colnames(Wfit) <- paste0("S__",seq_len(ncol(W)))
    Xfit <- X; colnames(Xfit) <- paste0("O__",seq_len(ncol(X)))
    
    joint_dat <- data.frame(cbind(s = as.numeric(s), y = as.numeric(y),
                                  Wfit, Xfit, check.names = FALSE))
    
    
    s_form <- as.formula(paste("s ~",paste(colnames(Wfit),collapse=" + ")))
    y_form <- as.formula(paste("y ~",paste(colnames(Xfit),collapse=" + ")))
    nongroup_fit <- selection(s_form, y_form, data = joint_dat)
    est_params <- nongroup_fit$estimate
  }
  else{
    est_params <- init_params
  }
  
  if(abs(est_params[pS+pO+2])>0.99){
    est_params[pS+pO+2] <- sign(est_params[pS+pO+2])*0.7
  }
  
  est_params[(pS+1):(pS+pO)] <- est_params[(pS+1):(pS+pO)]/est_params[pS+pO+1]
  est_params[pS+pO+1] = -log(est_params[pS+pO+1])
  est_params[pS+pO+2] = atanh(est_params[pS+pO+2])
  init <- est_params
  
  
  wS <- cbind(1,W[s==0,,drop=FALSE])
  wO <- cbind(1,W[s==1,,drop=FALSE])
  xO <- cbind(1,X[s==1,,drop=FALSE])
  yO <- y[s==1]
  twS <- t(wS)
  twO <- t(wO)
  txO <- t(xO)
  del <- c_del*sqrt(1/nrow(X))
  group_threshold <- c*sqrt(log(nrow(X))/nrow(X))
  
  if(missing(ridge_lambda)){
    ridge_lambda <- 0.5/nrow(X)
  }
  
  if(missing(lambda)){
    
    null_fit <- selection(s~1,y~1,method="ml",start=c(qnorm(mean(s==1)),mean(y[s==1]),log(sd(y[s==1])),0))
    null_params <- null_fit$estimate
    null_params <- c(null_params[1],rep(0,pS-1),null_params[2],rep(0,pO-1),null_params[3],null_params[4])
    
    null_params[(pS+1):(pS+pO)] <- null_params[(pS+1):(pS+pO)]/null_params[pS+pO+1]
    null_params[pS+pO+1] = -log(null_params[pS+pO+1])
    null_params[pS+pO+2] = atanh(null_params[pS+pO+2])
    grad_vec <- -1/nrow(X) *gradlik(null_params,wS,wO,xO,yO,twS,twO,txO)
    
    lambda.max <- 0
    for(j in 1:max(group)){
      lambda.max <- max(lambda.max, sqrt(sum(grad_vec[group==j]**2)) / group_mult[j])
    }
    
    if(log.lambda==TRUE){
      lambda = exp(seq(log(lambda.max*lambda.min), log(lambda.max), length.out=nlambda))
    } else{
      lambda = seq(lambda.max*lambda.min, lambda.max, length.out=nlambda)
    }
  }
  
  llam <- length(lambda)
  out_params <- matrix(0,nrow=length(init),ncol=llam)
  iter_list <- rep(0,llam)
  backtrack_list <- matrix(0,nrow=llam,ncol=4)
  colnames(backtrack_list) <- c("total","median","maximum","proportion")
  damping_list <- rep(0,llam)
  converged_list <- rep(FALSE,llam)
  
  penalty_weights <- ifelse(group == 0, 0, 1)
  
  out_list <- tryCatch({
    ridgefit(wS, wO, xO, yO, ridge_lambda, ridge_eps, max_iter,
             init, penalty_weights, twS, twO, txO, a_ls)}
    , error=function(e){return(list(params=rep(NA,length(init)),backtrack=NA,damping=NA))})
  
  ridge_init <- out_list$params
  
  if(any(is.na(ridge_init))){
    ridge_init <- init
  }
  
  if(abs(tail(ridge_init,1)) > atanh(0.99)){
    ridge_init[length(ridge_init)] <- sign(tail(ridge_init,1))*atanh(0.7)
  }
  
  new_init <- ridge_init
  
  for(i in 1:llam){
    out_list <- barfit(wS, wO, xO, yO, group, lambda[i],
                       eps, inner_eps, max_iter, group_mult,
                       del, new_init, method, twS, twO, txO, a_ls)
    
    if(is.null(out_list$backtrack)){
      out_list$backtrack <- NA
    }
    
    out_params[,i] <- out_list$params
    iter_list[i] <- out_list$iter
    converged_list[i] <- out_list$converged
    backtrack_list[i,] <- c(sum(out_list$backtrack),median(out_list$backtrack),
                            max(out_list$backtrack),sum(out_list$backtrack>0))
    damping_list[i] <- out_list$damping
    
    
    
    if(all(!is.na(out_params[,i])) && (i < llam)){
      if(sqrt(sum(out_params[-which(group==0),i]**2))<group_threshold){
        for(j in (i+1):(llam)){
          out_params[,j] <- out_list$params
          iter_list[j] <- 0
          converged_list[j] <- TRUE
          backtrack_list[j,] <- rep(0,4)
          damping_list[j] <- 0
        }
        break
      }
    }
    if(out_list$converged==TRUE){
      if(abs(tail(out_list$params,1))<atanh(0.99)){
        new_init <- out_list$params
      }
    }
  }
  
  
  loss <- rep(NA,ncol(out_params))
  bic <- rep(NA,ncol(out_params))
  df <- rep(NA,ncol(out_params))
  
  valid_idx <- which(!is.na(out_params[1,]))
  
  # In the case all of the iterations ran into errors
  if(length(valid_idx)==0){
    selection_params <- out_params[(1:pS),]
    outcome_params <- out_params[((pS+1):(pS+pO)),]
    sigma_params <- out_params[pS+pO+1,]
    rho_params <- out_params[pS+pO+2,]
    params_out <- list(selection=selection_params,outcome=outcome_params,sigma=sigma_params,rho=rho_params)
    out <- list(params=params_out,
                lambda=lambda,
                ridge_lambda=ridge_lambda,
                df=df,
                loss=loss,
                bic=bic,
                n=nrow(X),
                iter=iter_list,
                backtrack=backtrack_list,
                damping=damping_list,
                converged=converged_list,
                opt_params=NA,
                opt_lambda=NA,
                opt_bic=NA,
                nvalid= length(valid_idx))
    return(out)
  }
  
  valid_params <- out_params[,valid_idx]
  
  for(j in 1:max(group)){
    group_idx <- which(group==j)
    if(length(group_idx)>1){
      group_norm <- apply(valid_params[group_idx,],2,function(x){return(sqrt(sum(x**2)))})
    }
    else{
      group_norm <- abs(valid_params[group_idx,])
    }
    zero_set <- which(group_norm < group_threshold)
    valid_params[group_idx,zero_set] = 0
  }
  
  
  
  loss[valid_idx] <- apply(valid_params,2,loglik_new,
                           wS=cbind(1,W[s==0,]),
                           wO=cbind(1,W[s==1,]),
                           xO=cbind(1,X[s==1,]),
                           yO=y[s==1])
  
  df[valid_idx] <- apply(valid_params,2,function(x){return(sum(x!=0))}) - 4
  bic[valid_idx] <- df[valid_idx]*log(nrow(X)) - 2*loss[valid_idx]
  
  
  valid_params[pS+pO+2,] = tanh(valid_params[pS+pO+2,])
  valid_params[pS+pO+1,] = exp(-valid_params[pS+pO+1,])
  valid_params[(pS+1):(pS+pO),] = t(t(valid_params[(pS+1):(pS+pO),])*valid_params[pS+pO+1,])
  
  out_params[,valid_idx] <- valid_params
  
  bad_rho <- abs(out_params[pS+pO+2, valid_idx]) > 0.99
  converged_list[valid_idx[bad_rho]] <- FALSE
  
  bic2 <- bic
  bic2[converged_list==FALSE] <- NA
  
  if(sum(converged_list)==0){
    bic2 <- bic
    warning("No converged iterates! Check rho values")
  }
  
  best_idx <- which(bic2 == min(bic2,na.rm=TRUE))

  if(length(best_idx)>1){
    max_lam <- max(lambda[best_idx])
    best_idx <- (best_idx[lambda[best_idx]==max_lam])[1]
  }
  
  if(length(best_idx)>0){
    if(bic[best_idx] > min(bic,na.rm=TRUE)){
      warning("BIC for a non-converged lambda is lower than the optimal BIC - check BIC values versus rho values")
    }
  }
  
  opt_bic <- bic[best_idx]
  opt_params <- out_params[,best_idx]
  opt_lambda <- lambda[best_idx]
  
  rownames(out_params) <- c("(Intercept)",colnames(W),"(Intercept)",colnames(X),"sigma","rho")
  selection_params <- out_params[(1:pS),]
  outcome_params <- out_params[((pS+1):(pS+pO)),]
  sigma_params <- out_params[pS+pO+1,]
  rho_params <- out_params[pS+pO+2,]
  opt_selection_params <- selection_params[,best_idx]
  opt_outcome_params <- outcome_params[,best_idx]
  opt_sigma <-sigma_params[best_idx]
  opt_rho <- rho_params[best_idx]
  params_out <- list(selection=selection_params,outcome=outcome_params,sigma=sigma_params,rho=rho_params)
  opt_params_out <- list(selection=opt_selection_params,outcome=opt_outcome_params,sigma=opt_sigma,rho=opt_rho)
  
  out <- list(params=params_out,
              lambda=lambda,
              ridge_lambda=ridge_lambda,
              df=df,
              loss=loss,
              bic=bic,
              n=nrow(X),
              iter=iter_list,
              backtrack=backtrack_list,
              damping=damping_list,
              converged=converged_list,
              opt_params=opt_params_out,
              opt_lambda=opt_lambda,
              opt_bic=opt_bic,
              nvalid= length(valid_idx))
  
  return(out)
}

barfit <- function(wS, wO, xO, yO, group, lambda=1,
                   eps=1e-6, inner_eps=1e-6, max_iter=10000, group_mult,
                   del=1e-2,init,method=1, twS, twO, txO, a_ls=1e-4){
  
  if(missing(twS)){
    twS <- t(wS)
  }
  if(missing(twO)){
    twO <- t(wO)
  }
  if(missing(txO)){
    txO <- t(xO)
  }
  
  n <- nrow(wS) + nrow(wO)
  
  backtrack <- c()
  damping <- 0
  
  ridge_init <- init
  
  penalty_weights <- rep(0, length(group))
  penalty_sum <- rep(0,max(group))
  iter <- 0
  old_params <- ridge_init
  
  converged <- FALSE
  if(method==3){
    bar_out <- tryCatch({
      barfit_3(wS, wO, xO, yO, lambda, eps, max_iter,
               old_params, penalty_weights, twS, twO, txO,a_ls,del,group)
    }, error=function(e){return(list(params=rep(NA,length(ridge_init)),backtrack=NA,damping=NA))})
    
    params <- bar_out$params
    if(any(is.na(params))){
      return(list(params=rep(NA,length(ridge_init)),iter=iter,converged=FALSE,backtrack=backtrack,damping=damping))
    }
    backtrack <- c(backtrack,bar_out$backtrack)
    damping <- damping + bar_out$damping
    
    if(is.null(backtrack)){
      backtrack <- NA
    }
  

    return(list(params=params, iter=bar_out$iter, converged=bar_out$converged, backtrack=backtrack, damping=damping))
  }
  
  while(iter < max_iter){
    
    iter <- iter+1
    for(j in 1:max(group)){
      penalty_weights[group==j] = group_mult[j]/(sum(old_params[which(group==j)]**2)+del**2)
      
    }
    
    if(iter==1){
      for(j in 1:max(group)){
        penalty_sum[j] = group_mult[j]*(log(del**2 + sum(old_params[which(group==j)]**2)) - log(del**2))
      }
      new_obj <- -1/n * loglik_new(old_params, wS, wO, xO, yO) + 0.5*sum(lambda * penalty_sum)
    }
    
    bar_out <- tryCatch({
      if(method==1){
        barfit_1(wS, wO, xO, yO, lambda, inner_eps, max_iter,
                 old_params, penalty_weights, twS, twO, txO,a_ls)
      } else if(method==2){
        barfit_2(wS, wO, xO, yO, lambda, max_iter,
                 old_params, penalty_weights, twS, twO, txO,a_ls)
      } else if(method==3){
        barfit_3(wS, wO, xO, yO, lambda, inner_eps, max_iter,
                 old_params, penalty_weights, twS, twO, txO,a_ls,del,group)
      }
    }, error=function(e){return(list(params=rep(NA,length(ridge_init)),backtrack=NA,damping=NA))})
    new_params <- bar_out$params
    backtrack <- c(backtrack,bar_out$backtrack)
    damping <- bar_out$damping
    
    if(any(is.na(new_params))){
      return(list(params=rep(NA,length(ridge_init)),iter=iter,converged=FALSE,backtrack=backtrack,damping=damping))
    }
    
    if(bar_out$backtrack > 15){
      new_params <- old_params
      converged <- FALSE
      break
    }
    
    if(max(abs(old_params - new_params)) < eps){
      converged <- TRUE
      break
    }
    
    for(j in 1:max(group)){
      penalty_sum[j] = group_mult[j]*(log(del**2 + sum(new_params[which(group==j)]**2)) - log(del**2))
    }
    
    old_obj <- new_obj
    new_obj <- -1/n * loglik_new(new_params, wS, wO, xO, yO) + 0.5*sum(lambda * penalty_sum)
    
    if(abs(new_obj - old_obj)/(1 + abs(old_obj)) < eps){
      converged <- TRUE
      break
    }
    
    old_params <- new_params
    
  }
  return(list(params=new_params, iter=iter, converged=converged, backtrack=backtrack, damping=damping))
}

barfit_1 <- function(wS, wO, xO, yO, lambda, eps, max_iter,
                     old_params, penalty_weights, twS, twO, txO, a_ls){
  out_list <- ridgefit(wS, wO, xO, yO, lambda, eps, max_iter,
                       old_params, penalty_weights, twS, twO, txO, a_ls)
  return(out_list)
}

barfit_2 <- function(wS, wO, xO, yO, lambda, max_iter,
                     old_params, penalty_weights, twS, twO, txO,a_ls){
  
  damping <- 0
  backtrack <- 0
  current_pen <- lambda * penalty_weights
  n <- nrow(wS)+nrow(wO)
  H <- -1/n * hesslik(old_params, wS, wO, xO, yO, twS, twO, txO) + diag(current_pen)
  g <- -1/n * gradlik(old_params, wS, wO, xO, yO, twS, twO, txO) + current_pen * old_params
  
  change <- -1*solve(H, g)
  if(sum(g*change)>0){
    damping <- damping +1
    test_eig <- eigen(H)
    test_eigvals <- test_eig$values
    test_eigvals[test_eigvals<0] <- min(abs(test_eigvals))
    H <- test_eig$vectors %*% diag(test_eigvals) %*% t(test_eig$vectors)
    change <- -1*solve(H,g)
  }
  
  step_size <- 1
  old_obj <- -1/n * loglik_new(old_params, wS, wO, xO, yO) + 0.5*sum(current_pen * old_params**2)
  while(TRUE){
    new_params <- old_params + step_size*change
    new_obj <- -1/n * loglik_new(new_params, wS, wO, xO, yO) + 0.5*sum(current_pen * new_params**2)
    condition <- new_obj - old_obj - a_ls * step_size * sum(g*change)
    if(condition < 0){
      break
    }
    step_size <- step_size * 0.5
    backtrack <- backtrack + 1
    if(backtrack > 15){
      break
    }
  }
  return(list(params=new_params, backtrack=backtrack, damping=damping))
}

barfit_3 <- function(wS, wO, xO, yO, lambda, eps, max_iter,
                     old_params, penalty_weights, twS, twO, txO, a_ls,del,group){
  out_list <- ridgefit2(wS, wO, xO, yO, lambda, eps, max_iter,
                       old_params, penalty_weights, twS, twO, txO, a_ls,del,group)
  return(out_list)
}

##################

ridgefit <- function(wS, wO, xO, yO, lambda, eps, max_iter,
                     init, penalty_weights, twS, twO, txO, a_ls){
  
  if(missing(twS)){
    twS <- t(wS)
  }
  if(missing(twO)){
    twO <- t(wO)
  }
  if(missing(txO)){
    txO <- t(xO)
  }
  n <- nrow(wS) + nrow(wO)
  iter <- 0
  damping <- 0
  backtrack_list <- c()
  current_pen <- lambda * penalty_weights
  converged <- FALSE
  params <- init
  old_loglik <- -1/n * loglik_new(params, wS, wO, xO, yO) + 0.5*sum(current_pen * params**2)
  while(iter < max_iter){
    backtrack <- 0
    iter <- iter + 1
    old_params <- params
    grad <- -1/n * gradlik(old_params, wS, wO, xO, yO, twS, twO, txO) + current_pen*old_params
    
    if(sqrt(sum(grad**2)) < eps){
      converged = TRUE
      break
    }
    
    hess <- -1/n * hesslik(old_params, wS, wO, xO, yO, twS, twO, txO) + diag(current_pen)
    change <- solve(hess,grad)
    
    if(sum(grad*change)<0){
      damping <- damping +1
      test_eig <- eigen(hess)
      test_eigvals <- test_eig$values
      test_eigvals[test_eigvals<0] <- min(abs(test_eigvals))
      hess <- test_eig$vectors %*% diag(test_eigvals) %*% t(test_eig$vectors)
      change <- solve(hess,grad)
    }
    params <- old_params - change
    new_loglik <- -1/n * loglik_new(params, wS, wO, xO, yO) + 0.5*sum(current_pen * params**2)
    
    while(old_loglik - a_ls*sum(grad*change) < new_loglik){
      backtrack <- backtrack + 1
      change <- change/2
      params <- old_params - change
      new_loglik <- -1/n * loglik_new(params, wS, wO, xO, yO) + 0.5*sum(current_pen * params**2)
      if(backtrack > 15){
        params <- old_params
        converged = FALSE
        break
      }
    }
    backtrack_list <- c(backtrack_list,backtrack)
    
    
    if(max(abs(old_params - params)) < eps){
      converged <- TRUE
      break
    }
    
    
    if(abs(new_loglik - old_loglik)/(1 + abs(old_loglik)) < eps){
      converged <- TRUE
      break
    }
    
    old_loglik <- new_loglik
  }
  
  return(list(params=params, iter=iter, converged=converged, backtrack=backtrack, damping=damping))
}

hesslik <- function(params,
                    wS,wO,xO,yO,
                    twS,twO,txO) {
  
  if(missing(twS)){
    twS <- t(wS)
  }
  if(missing(twO)){
    twO <- t(wO)
  }
  if(missing(txO)){
    txO <- t(xO)
  }
  
  pS = ncol(wS)
  pO = ncol(xO)
  alpha = params[1:pS]
  beta = params[(pS+1):(pS+pO)]
  sigma = params[pS+pO+1]
  rho = params[pS+pO+2]
  nOO = nrow(wO)
  nS = nrow(wS)
  
  sinhrho = sinh(rho)
  coshrho = cosh(rho)
  expsigma = exp(sigma)
  
  res0 = as.vector(-1 * wS %*% alpha)
  res1 = as.vector(wO %*% alpha)
  res2 = as.vector(expsigma * yO - xO %*% beta)
  res3 = as.vector(coshrho * res1 + sinhrho * res2)
  
  res0_imr = res0
  res0_imr = exp(dnorm(res0_imr, log=TRUE) - pnorm(res0_imr, log.p=TRUE))
  res0_imr = -1 * res0_imr * (res0 + res0_imr)
  
  
  v2 = as.vector(res3)
  v2 = exp(dnorm(v2, log=TRUE) - pnorm(v2, log.p=TRUE))
  
  v3 = -1 * v2 * (v2 + res3)
  
  hess = matrix(0, nrow = pS + pO + 2, ncol = pS + pO + 2)
  
  v4 = v3 * sinhrho**2
  v5 = sinhrho * res1 + coshrho * res2
  v6 = v3 * v5
  m1 = wO * v3
  
  hess[1:pS,1:pS] = coshrho**2 * (twO %*% m1) + twS %*% (wS * res0_imr)
  hess[(pS+1):(pS+pO),1:pS] = -1 * sinh(2 * rho) / 2 * (txO %*% m1)
  hess[(pS+1):(pS+pO),(pS+1):(pS+pO)] = txO %*% (xO * (v4 - 1))
  hess[pS+pO+1,1:pS] = sinh(2 * rho) / 2 * expsigma * (twO %*% (v3 * yO))
  hess[pS+pO+1,(pS+1):(pS+pO)] = expsigma * txO %*% (yO * (1 - v4))
  hess[pS+pO+1, pS+pO+1] = expsigma * sum(yO * (sinhrho * v2 + xO %*% beta) + expsigma * (yO**2) * (v4 - 2))
  hess[pS+pO+2,1:pS] = twO %*% (coshrho * v6 + sinhrho * v2)
  hess[pS+pO+2,(pS+1):(pS+pO)] = -1 * txO %*% (sinhrho * v6 + coshrho * v2)
  hess[pS+pO+2, pS+pO+1] = expsigma * sum(yO * (sinhrho*v6 + coshrho*v2))
  hess[pS+pO+2, pS+pO+2] = sum(v3 * v5**2 + res3 * v2)
  upper <- upper.tri(hess)
  hess[upper] <- t(hess)[upper]
  return(hess)
}

gradlik <- function(params,wS,wO,xO,yO,twS,twO,txO){
  
  if(missing(twS)){
    twS <- t(wS)
  }
  if(missing(twO)){
    twO <- t(wO)
  }
  if(missing(txO)){
    txO <- t(xO)
  }
  
  pS = ncol(wS)
  pO = ncol(xO)
  nO = nrow(wO)
  nS = nrow(wS)
  alpha = params[1:pS]
  beta = params[(pS+1):(pS+pO)]
  sigma = params[pS+pO+1]
  rho = params[pS+pO+2]
  expsigma = exp(sigma)
  coshrho = cosh(rho)
  sinhrho = sinh(rho)
  
  res0 = -1 * wS %*% alpha
  res1 = wO %*% alpha
  res2 = expsigma*yO - xO %*% beta
  res3 = coshrho * res1 + sinhrho * res2
  
  v4 = sinhrho * res1 + coshrho * res2
  
  
  res0 = exp(dnorm(res0, log=TRUE) - pnorm(res0, log.p=TRUE))
  
  res3 = exp(dnorm(res3, log=TRUE) - pnorm(res3, log.p=TRUE))
  
  v5 = res2 - sinhrho * res3
  
  out <- rep(0,pS+pO+2)
  
  out[1:pS] = coshrho * (twO %*% res3) - twS %*% res0;
  out[(pS+1):(pS+pO)] = txO %*% v5
  out[pS+pO+1] = nO - expsigma * sum(yO * v5)
  out[pS+pO+2] = sum(res3 * v4)
  
  
  return(out)
}


loglik_new <- function(params, wS, wO, xO, yO) {
  pS = ncol(wS)
  pO = ncol(xO)
  nO = nrow(wO)
  nS = nrow(wS)
  alpha = params[1:pS]
  beta = params[(pS+1):(pS + pO)]
  sigma = params[pS+pO+1]
  rho = params[pS+pO+2]
  
  res0 = -1 * (wS %*% alpha)
  res1 = wO %*% alpha
  res2 = exp(sigma)*yO - (xO %*% beta)
  res3 = cosh(rho)*res1 + sinh(rho)*res2
  
  res0 = pnorm(res0,log.p=TRUE)
  res3 = pnorm(res3,log.p=TRUE)
  
  
  out = sum(res0) + sum(res3) - sum(res2*res2) / 2 + nO * (sigma - log(2*pi)/2)
  return(out)
}

##########################################


ridgefit2 <- function(wS, wO, xO, yO, lambda, eps, max_iter,
                      init, penalty_weights, twS, twO, txO, a_ls, del, group){
  
  if(missing(twS)){
    twS <- t(wS)
  }
  if(missing(twO)){
    twO <- t(wO)
  }
  if(missing(txO)){
    txO <- t(xO)
  }
  

  
  n <- nrow(wS) + nrow(wO)
  iter <- 0
  damping <- 0
  backtrack_list <- c()
  current_pen <- lambda * penalty_weights
  converged <- FALSE
  params <- init
  
  norm_param <- rep(0,length(group))
  norm_param2 <- rep(0,sum(group>0) )
  
  for(j in 1:max(group)){
    norm_param[j] <- sum(params[group==j]**2)
    norm_param2[group[group>0]==j] <- norm_param[j]
  }
  
  old_loglik <- -1/n * loglik_new(params, wS, wO, xO, yO)
  old_loglik <- old_loglik + 0.5*lambda*sum(log(norm_param + del**2) - log(del**2))
  #print(init)
  while(iter < max_iter){
    

    
    backtrack <- 0
    iter <- iter + 1
    
    if(abs(tail(params,1)) >atanh(0.999)){
      params <- NA
      converged <- FALSE
      break
    }
    
    old_params <- params
    grad <- -1/n * gradlik(old_params, wS, wO, xO, yO, twS, twO, txO)
    for(j in 1:max(group)){
      grad[group==j] <- grad[group==j] + lambda*params[group==j]/(norm_param[j] + del**2)
    }
    
    if(sqrt(sum(grad**2)) < eps){
      converged = TRUE
      break
    }
    
    hess <- -1/n * hesslik(old_params, wS, wO, xO, yO, twS, twO, txO)
    
    for(j in 1:max(group)){
      diag(hess)[group==j] <- diag(hess)[group==j] + lambda/(norm_param[j] + del**2)
      hess[group==j,group==j] <- hess[group==j,group==j] - 2*lambda*(params[group==j]%*%t(params[group==j]))/(norm_param[j] + del**2)**2
    }
    change <- solve(hess,grad)
    
    if(sum(grad*change)<0){
      damping <- damping +1
      test_eig <- eigen(hess)
      test_eigvals <- test_eig$values
      test_eigvals[test_eigvals<0] <- min(abs(test_eigvals))
      hess <- test_eig$vectors %*% diag(test_eigvals) %*% t(test_eig$vectors)
      change <- solve(hess,grad)
    }
    params <- old_params - change
    
    for(j in 1:max(group)){
      norm_param[j] <- sum(params[group==j]**2)
      norm_param2[group[group>0]==j] <- norm_param[j]
    }
    
    new_loglik <- -1/n * loglik_new(params, wS, wO, xO, yO)
    new_loglik <- new_loglik + 0.5*lambda*sum(log(norm_param + del**2) - log(del**2))
    
    while(old_loglik - a_ls*sum(grad*change) < new_loglik){
      backtrack <- backtrack + 1
      change <- change/2
      params <- old_params - change
      for(j in 1:max(group)){
        norm_param[j] <- sum(params[group==j]**2)
        norm_param2[group[group>0]==j] <- norm_param[j]
      }
      new_loglik <- -1/n * loglik_new(params, wS, wO, xO, yO)
      new_loglik <- new_loglik + 0.5*lambda*sum(log(norm_param + del**2) - log(del**2))
      if(backtrack > 15){
        converged = FALSE
        break
      }
    }
    backtrack_list <- c(backtrack_list,backtrack)
    
    
    if(max(abs(old_params - params)) < eps){
      converged <- TRUE
      break
    }
    
    
    if(abs(new_loglik - old_loglik)/(1 + abs(old_loglik)) < eps){
      converged <- TRUE
      break
    }
    
    old_loglik <- new_loglik
  }
  
  return(list(params=params, iter=iter, converged=converged, backtrack=backtrack, damping=damping))
}


##################

test_pen <- function(params,group,del=1e-5){
  norm_param <- rep(0,max(group))
  for(j in 1:max(group)){
    norm_param[j] <- sum(params[group==j]**2)
  }
  return(0.5*sum(log(norm_param + del**2) - log(del**2)))
}

test_hess <- function(params,group,del=1e-5){
  norm_param <- rep(0,max(group))
  hess <- diag(rep(0,length(params)))
  for(j in 1:max(group)){
    norm_param[j] <- sum(params[group==j]**2)
  }
  
  for(j in 1:max(group)){
    diag(hess)[group==j] <- diag(hess)[group==j] + 1/(norm_param[j] + del**2)
    hess[group==j,group==j] <- hess[group==j,group==j] - 2*(params[group==j]%*%t(params[group==j]))/(norm_param[j] + del**2)**2
  }
  
  return(hess)
}


obj_fun <- function(params,wS,wO,xO,yO,n,lambda,del,group){
  loglik <- -1/n * loglik_new(params, wS, wO, xO, yO)
  for(j in 1:max(group)){
    loglik <- loglik + 0.5*lambda*log(sum(params[group==j]**2) + del**2) - 0.5*log(del**2)
  }
  return(loglik)
}

obj_grad <- function(params,wS,wO,xO,yO,n,lambda,del){
  grad <- -1/n * gradlik(params, wS, wO, xO, yO, twS, twO, txO)
  for(j in 1:max(group)){
    grad[group==j] <- grad[group==j] + lambda*params[group==j]/(sum(params[group==j]**2) + del**2)
  }
  return(grad)
}

obj_hess <- function(params,wS,wO,xO,yO,n,lambda,del,group){
  hess <- -1/n * hesslik(old_params, wS, wO, xO, yO, twS, twO, txO)

  for(j in 1:max(group)){
    diag(hess)[group==j] <- diag(hess)[group==j] + lambda/(sum(params[group==j]**2) + del**2)
    hess[group==j,group==j] <- hess[group==j,group==j] - 2*lambda*(params[group==j]%*%t(params[group==j]))/(sum(params[group==j]**2) + del**2)**2
  }
  return(hess)
}
