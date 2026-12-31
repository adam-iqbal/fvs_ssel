fvs_ssel_fixed <- function(W,X,s,y, group_sel, group_out, penalty="grLasso",
                        lambda,nlambda=200,lambda.min=1e-4,log.lambda=TRUE,
                        eps=1e-6,inner_eps=1e-7,max_iter=200,inner_max_iter=10,
                        gamma,group_multiplier,penalty.factors=NULL){
  require(sampleSelection)
  # Main function for the fixed penalties (technically returns something for coordinate BAR but the algorithm is mathematically flawed for that penalty so not recommended)
  # Parameters are as follows:
  # W - The design matrix for selection equation, without intercept
  # X - The design matrix for outcome equation, without intercept
  # s - I(s* > 0), the vector of 1s and 0s for whether the outcome has been observed or not
  # y - The outcome (with missing outcomes labelled as NA)
  # group_sel - Group labels for each variable in W, variables with group label 0 will be unpenalized
  # group_out - Group labels for each variable in X, variables with group label 0 will be unpenalized
  # penalty - Penalty function, supported are LASSO, SCAD, MCP, SELO, SICA and cycBAR (with "gr" in front also being fine)
  #           ALASSO should be used by specifying LASSO and supplying the adaptive weights as a vector (of group length) to penalty.factors
  #           Default is LASSO
  # lambda - Grid of lambda to search, if unspecified will construct a grid using other parameters
  # nlambda - Number of lambda values in grid to contsruct, if lambda grid is unspecified
  # lambda.min - Minimum lambda of grid relative to lambda.max (which is computed via the gradient rule), if lambda grid is unspecified
  # log.lambda - If FALSE, constructs lambda grid on a linear scale, if TRUE constructs lambda grid on a logarithmic scale
  # eps - Tolerance for the outer loop
  # inner_eps - Tolerance for the inner coordinate descent loop
  # max_iter - Maximum number of outer iterations
  # inner_max_iter - Maximum number of coordinate descent iterations, set to small (10) by default
  # gamma - Regularizaton parameter for SCAD, MCP, SELO and SICA, default is 3.7 for SCAD, 3 for MCP and 0.01 for both SELO and SICA
  # group_multiplier - Vector of group weights (each index corresponding to a group), set to sqrt(groupsize) if unspecified
  # penalty.factors - Adaptive weights for Adaptive LASSO, can in principle work with any penalty but is untested with penalties other than LASSO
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
  
  if(is.null(colnames(W))) colnames(W) <- paste("W",1:ncol(W),sep='')
  if(is.null(colnames(X))) colnames(X) <- paste("X",1:ncol(X),sep='')
  
  wS <- cbind(1,W[s==0,])
  wO <- cbind(1,W[s==1,])
  xO <- cbind(1,X[s==1,])
  yO <- y[s==1]
  twS <- t(wS)
  twO <- t(wO)
  txO <- t(xO)
  
  Wfit <- W; colnames(Wfit) <- paste0("S__",seq_len(ncol(W)))
  Xfit <- X; colnames(Xfit) <- paste0("O__",seq_len(ncol(X)))
  
  joint_dat <- data.frame(cbind(s = as.numeric(s), y = as.numeric(y),
                                Wfit, Xfit, check.names = FALSE))
  
  
  s_form <- as.formula(paste("s ~",paste(colnames(Wfit),collapse=" + ")))
  y_form <- as.formula(paste("y ~",paste(colnames(Xfit),collapse=" + ")))
  nongroup_fit <- selection(s_form, y_form, data = joint_dat, method="ml")
  est_params <- nongroup_fit$estimate
  pS <- ncol(W) + 1
  pO <- ncol(X) + 1
  est_params[(pS+1):(pS+pO)] <- est_params[(pS+1):(pS+pO)]/est_params[pS+pO+1]
  est_params[pS+pO+1] = -log(est_params[pS+pO+1])
  est_params[pS+pO+2] = atanh(est_params[pS+pO+2])
  
  # if(abs(est_params[pS+pO+2])>atanh(0.99)){
  #   w_idx_ind <- c(which(summary(nongroup_fit)$estimate[2:pS,4]<0.05))
  #   x_idx_ind <- c(which(summary(nongroup_fit)$estimate[(pS+2):(pS+pO),4]<0.05))
  #   w_idx <- c()
  #   for(g in 1:max(group_sel)){
  #     group_idx <- which(group_sel==g)
  #     if(any(group_idx %in% w_idx_ind)){
  #       w_idx <- c(w_idx,group_idx+1)
  #     }
  #   }
  #   x_idx <- c()
  #   for(g in 1:max(group_out)){
  #     group_idx <- which(group_out==g)
  #     if(any(group_idx %in% x_idx_ind)){
  #       x_idx <- c(x_idx,group_idx+1)
  #     }
  #   }
  # 
  #   # if(is.null(w_idx)){
  #   #   w_idx <- numeric(0)
  #   # }
  #   # if(is.null(x_idx)){
  #   #   x_idx <- numeric(0)
  #   # }
  # 
  # 
  #   # print(w_idx)
  #   # print(x_idx)
  # 
  #   s_vars <- (colnames(Wfit))[w_idx-1]
  #   y_vars <- colnames(Xfit)[x_idx-1]
  #   selected_vars <- c(1,w_idx,pS+1,x_idx+pS,pS+pO+1,pS+pO+2)
  # 
  #   # print(selected_vars)
  #   # print(s_vars)
  #   # print(y_vars)
  #   if(length(selected_vars)==4){
  #     selected_vars <- c(1,pS+1,pS+pO+1,pS+pO+2)
  #     s_form <- as.formula("s ~ 1")
  #     y_form <- as.formula("y ~ 1")
  #     nongroup_fit2 <- selection(s~1,y~1,method="ml",start=c(qnorm(mean(s==1)),mean(y[s==1]),log(sd(y[s==1])),0))
  #   } else{
  #     s_form <- as.formula(paste("s ~",paste(s_vars,collapse=" + ")))
  #     if(length(s_vars)==0){
  #       s_form <- as.formula("s ~ 1")
  #     }
  #     y_form <- as.formula(paste("y ~",paste(y_vars,collapse=" + ")))
  #     if(length(y_vars)==0){
  #       y_form <- as.formula("y ~ 1")
  #     }
  #     # print(s_form)
  #     # print(y_form)
  #     # print(x_idx)
  #     # print(selected_vars)
  #     nongroup_fit2 <- selection(s_form, y_form, data = joint_dat)
  #   }
  # 
  #   est_params2 <- nongroup_fit2$estimate
  #   if(abs(tail(est_params2,1))<0.99){
  #     est_params <- rep(0,length(est_params))
  #     est_params[selected_vars] <- est_params2
  #     pS <- ncol(W) + 1
  #     pO <- ncol(X) + 1
  # 
  #     est_params[(pS+1):(pS+pO)] <- est_params[(pS+1):(pS+pO)]/est_params[pS+pO+1]
  #     est_params[pS+pO+1] = -log(est_params[pS+pO+1])
  #     est_params[pS+pO+2] = atanh(est_params[pS+pO+2])
  #   } else{
  #     est_params[pS+pO+2] <- 0.99*sign(est_params[pS+pO+2])
  #   }
  # }
  
  if(abs(est_params[pS+pO+2])>atanh(0.99)){
    est_params[pS+pO+2] <- atanh(0.7)*sign(est_params[pS+pO+2])
  }
  
  # hess <- -1*hesslik(est_params,wS,wO,xO,yO,twS,twO,txO)
  # 
  # if(any(is.na(hess))){
  #   return(list(opt_bic=NA))
  # }
  # 
  # hesseig <- eigen(hess)
  # eigvals <- hesseig$values
  # if(any(eigvals<0)){
  #   test_eig <- eigen(hess)
  #   test_eigvals <- test_eig$values
  #   test_eigvals[test_eigvals<0] <- min(abs(test_eigvals))
  #   hess <- test_eig$vectors %*% diag(test_eigvals) %*% t(test_eig$vectors)
  #   hesseig$values <- test_eigvals
  #   eigvals <- test_eigvals
  # }
  
  if(penalty=="grLASSO" || penalty=="LASSO" || penalty=="grLasso" || penalty=="Lasso"){
    penalty_fun <- lasso_pen
    thresh_fun <- lasso_thresh
  } else if(penalty=="grMCP" || penalty=="MCP"){
    penalty_fun <- mcp_pen
    thresh_fun <- mcp_thresh
  } else if(penalty=="grSCAD" || penalty=="SCAD"){
    penalty_fun <- scad_pen
    thresh_fun <- scad_thresh
  } else if(penalty=="grSICA" || penalty=="SICA"){
    penalty_fun <- sica_pen
    thresh_fun <- sica_thresh
  } else if(penalty=="grSELO" || penalty=="SELO"){
    penalty_fun <- selo_pen
    thresh_fun <- selo_thresh
  } else if(penalty=="grBAR" || penalty=="BAR" || penalty=="grcycBAR" || penalty=="cycBAR"){
    penalty_fun <- cycbar_pen
    thresh_fun <- cycbar_thresh
  } else{
    print("Unrecognized penalty - using Lasso/grLasso")
    penalty_fun <- lasso_pen
    thresh_fun <- lasso_thresh
  }
  
  if(is.null(penalty.factors)){
    penalty.factors <- rep(1,max(group))
  }
  
  if(missing(group_multiplier)){
    group_mult = rep(1,max(group))
    for(j in 1:max(group)){
      group_mult[j] <- sqrt(sum(group==j))
    }
  } else{
    group_mult = group_multiplier
  }
  
  if(missing(lambda)){
    
    null_fit <- selection(s~1,y~1,method="ml",start=c(qnorm(mean(s==1)),mean(y[s==1]),sd(y[s==1]),0))
    null_params <- null_fit$estimate
    null_params <- c(null_params[1],rep(0,pS-1),null_params[2],rep(0,pO-1),null_params[3],null_params[4])
    
    null_params[(pS+1):(pS+pO)] <- null_params[(pS+1):(pS+pO)]/null_params[pS+pO+1]
    null_params[pS+pO+1] = -log(null_params[pS+pO+1])
    null_params[pS+pO+2] = atanh(null_params[pS+pO+2])
    grad_vec <- -1/nrow(X) *gradlik(null_params,wS,wO,xO,yO,twS,twO,txO)
    
    lambda.max <- 0
    for(j in 1:max(group)){
      lambda.max <- max(lambda.max, sqrt(sum(grad_vec[group==j]**2))/ (group_mult[j] * penalty.factors[j]))
    }
    
    if (log.lambda) {
      if (lambda.min==0) {
        lambda <- c(exp(seq(log(lambda.max), log(0.001*lambda.max), length=nlambda-1)), 0)
      } else {
        lambda <- exp(seq(log(lambda.max), log(lambda.min*lambda.max), length=nlambda))
      }
    } else {
      if (lambda.min==0) {
        lambda <- c(seq(lambda.max, 0.001*lambda.max, length = nlambda-1), 0)
      } else {
        lambda <- seq(lambda.max, lambda.min*lambda.max, length = nlambda)
      }
    }
  }
  
  if(missing(gamma)){
    if(penalty=="grMCP" || penalty=="MCP"){
      gamma <- 3
    } else if(penalty=="grSCAD" || penalty=="SCAD"){
      gamma <- 3.7
    } else if((penalty=="grSELO") || (penalty=="grSICA") || (penalty=="SELO") || (penalty=="SICA")){
      gamma <- 0.01
    } else{
      gamma <- 0
    }
  }
  
  lambda <- sort(lambda)
  
  # if(abs(est_params[pS+pO+2])>atanh(0.95)){
  #   est_params[pS+pO+2] <- sign(est_params[pS+pO+2])*0.95
  # }
  
  init_b <- est_params
  
  # if(abs(est_params[pS+pO+2])>atanh(0.99)){
  #   init_b <- null_params
  #   lambda <- sort(lambda,decreasing=TRUE)
  # }
  
  llam <- length(lambda)
  lpsi <- length(gamma)
  gamma_extend <- rep(gamma, each=llam)
  lambda_extend <- rep(lambda, lpsi)
  
  fit_out <- my_gdfit(W,X,s,y, nrow(X), penalty_fun, thresh_fun, group, lambda_extend, gamma_extend, eps, inner_eps,
                      max_iter, inner_max_iter, group_mult, init_b, penalty.factors,
                      wS,wO,xO,yO,twS,twO,txO)
  iterations <- fit_out$iterations
  theta <- fit_out$beta
  
  loss <- apply(theta,2,loglik_new,wS,wO,xO,yO)
  
  rownames(theta) <- c("(Intercept)",colnames(W),"(Intercept)",colnames(X),"sigma","rho")
  df <- apply(theta,2,function(x){return(sum(x!=0))}) - 4
  theta[pS+pO+2,] = tanh(theta[pS+pO+2,])
  theta[pS+pO+1,] = exp(-theta[pS+pO+1,])
  theta[(pS+1):(pS+pO),] = t(t(theta[(pS+1):(pS+pO),])*theta[pS+pO+1,])
  
  bic <- df*log(nrow(X)) - 2*loss
  
  converged <- fit_out$converged
  converged[abs(theta[pS+pO+2,])>0.99] <- FALSE
  bic2 <- bic
  bic2[converged==FALSE] <- NA
  
  if(sum(converged)==0){
    bic2 <- bic
    warning("No converged iterates! Check rho values")
  }
  
  best_idx <- which(bic2 == min(bic2,na.rm=TRUE))
  
  if(length(best_idx)>1){
    max_lam <- max(lambda_extend[best_idx])
    best_idx <- (best_idx[lambda_extend[best_idx]==max_lam])[1]
  }
  
  
  if(length(best_idx)>0){
    if(bic[best_idx] > min(bic,na.rm=TRUE)){
      warning("BIC for a non-converged lambda is lower than the optimal BIC - check BIC values versus rho values")
    }
  }
  

  opt_lambda <- lambda_extend[best_idx]
  opt_gamma <- gamma_extend[best_idx]
  opt_bic <- bic[best_idx]
  
  hyper_grid <- cbind(lambda_extend,gamma_extend,bic)
  colnames(hyper_grid) <- c("lambda","gamma","BIC")
  
  selection_params <- theta[(1:pS),]
  outcome_params <- theta[((pS+1):(pS+pO)),]
  sigma_params <- theta[pS+pO+1,]
  rho_params <- theta[pS+pO+2,]
  opt_selection_params <- selection_params[,best_idx]
  opt_outcome_params <- outcome_params[,best_idx]
  opt_sigma <-sigma_params[best_idx]
  opt_rho <- rho_params[best_idx]
  params_out <- list(selection=selection_params,outcome=outcome_params,sigma=sigma_params,rho=rho_params)
  opt_params_out <- list(selection=opt_selection_params,outcome=opt_outcome_params,sigma=opt_sigma,rho=opt_rho)
  
  out <- list(params=params_out,
              group=group,
              lambda=lambda,
              gamma=gamma,
              hyper_grid=hyper_grid,
              df=df,
              loss=loss,
              bic=bic,
              penalty=penalty,
              n=nrow(X),
              iter=iterations,
              converged=converged,
              backtrack=fit_out$backtrack,
              inner_iter=fit_out$inner_iter,
              damping=fit_out$damping,
              opt_params=opt_params_out,
              opt_lambda=opt_lambda,
              opt_gamma=opt_gamma,
              opt_bic=opt_bic)
  
  
  return(out)
}

my_gdfit <- function(W,X,s,y, n, penalty_fun, thresh_fun, group, lambda, gamma, eps, inner_eps,
                     max_iter, inner_max_iter, group_mult, init_b, penalty.factors,
                     wS,wO,xO,yO,twS,twO,txO){
  
  tol <- eps
  output_b <- matrix(data=NA,ncol=length(lambda),nrow=ncol(W)+ncol(X)+4)
  iter_list <- rep(0,length(lambda))
  converged_list <- rep(FALSE,length(lambda))
  damping_list <- rep(0,length(lambda))
  backtrack_list <- matrix(0,nrow=length(lambda),ncol=4)
  inner_iter_list <- matrix(0,nrow=length(lambda),ncol=4)
  colnames(backtrack_list) <- c("total","median","maximum","proportion")
  colnames(inner_iter_list) <- c("total","median","maximum","minimum")
  new_init_b <- init_b
  for(l in 1:length(lambda)){
    
    b <- new_init_b
    
    # if(l==151){
    #   b <- est_params2
    # }
    
    new_b <- b

    
    lam <- lambda[l]
    converged <- FALSE
    total_iter <- 0
    outer_iter <- 0
    new_loglik <-  -1/n*loglik_new(b,wS,wO,xO,yO)
    
    penalty_sum <- 0
    for(g in 1:max(group)){
      z_norm <- sqrt(sum(b[group==g]**2))
      penalty_sum <- penalty_sum + penalty_fun(z_norm,lam*group_mult[g]*penalty.factors[g],gamma[l])
    }
    new_obj <- new_loglik + penalty_sum

    decrease=TRUE
    backtrack <- c()
    inner_iter <- c()
    damping <- 0
    rho_check <- 0
    while(total_iter < max_iter){
      
      
      
      backtrack_count <- 0
      old_b <- b
      maxchange2 <- 0
      hess <- -1*hesslik(b,wS,wO,xO,yO,twS,twO,txO)
      
      grad <- -1*gradlik(b,wS,wO,xO,yO,twS,twO,txO)
      
      if(any(is.na(hess)) || any(is.nan(hess))){
        b <- rep(NA,length(b))
        # print("hess issue")
        converged <- FALSE
        break
      }
      hesseig <- tryCatch({eigen(hess,TRUE)},error=function(e){list(values=NA)})
      eigvals <- hesseig$values
      if(any(is.na(eigvals)) || any(is.nan(eigvals))){
        b <- rep(NA,length(b))
        # print("eigvals issue")
        converged <- FALSE
        break
      }
      
      eig_tol <- max(1e-10,min(abs(eigvals)))
      if(max(abs(tail(b,1)))>5){
        converged <- FALSE
        break
      }
      if(any(eigvals<eig_tol)){
        damping <- damping+1
        test_eigvals <- hesseig$values
        test_eigvals[test_eigvals<eig_tol] <- eig_tol
        hess <- hesseig$vectors %*% diag(test_eigvals) %*% t(hesseig$vectors)
        hesseig$values <- test_eigvals
        eigvals <- test_eigvals
      }
      if(any(eigvals<0)){
        damping <- damping+1
        test_eigvals <- hesseig$values
        test_eigvals[test_eigvals<0] <- min(abs(test_eigvals))
        hess <- hesseig$vectors %*% diag(test_eigvals) %*% t(hesseig$vectors)
        hesseig$values <- test_eigvals
        eigvals <- test_eigvals
      }
      
      # pseudoX <- hesseig$vectors %*% diag((eigvals) ** (1/2)) %*% t(hesseig$vectors)
      # test_y <- tryCatch({solve(pseudoX,grad)},error=function(e){NA})
      # if(any(is.na(test_y)) || any(is.nan(test_y))){
      #   print("pseudox invert issue")
      #   b <- rep(NA,length(b))
      #   converged <- FALSE
      #   break
      # }
      # 
      # pseudoY <- pseudoX %*% b - test_y
      
      hesseig_0 <- rep(0,sum(group==0))
      hesseig_1 <- rep(0,max(group))
      
      
      for(j in which(group==0)){
        hesseig_0[j] <- hess[j,j]/nrow(X)
      }
      
      for(g in 1:max(group)){
        j_cols <- as.integer(which(group==g))
        # hesseig_1[g] <- sum(hess[j_cols + (j_cols - 1) * length(b)])/nrow(X)
        if(length(j_cols)==1){
          hesseig_1[g] <- hess[j_cols,j_cols]/nrow(X)
        } else{
          hesseig_1[g] <- eigen(hess[j_cols,j_cols], symmetric = TRUE,
                                only.values = TRUE)$values[1] / nrow(X)
        }
      }
      
      # if(any(1/hesseig_1 > 3.7)){
      #   print(c(l,total_iter))
      #   print(1/hesseig_1)
      # }
      
      b_list <- tryCatch({my_gdfit_inner(b,group,group_mult,penalty.factors,thresh_fun,lam,gamma[l],
                                        hess,hesseig_0,hesseig_1,n,inner_eps,inner_max_iter,grad)},
                         error=function(e){list(b=rep(NA,length(b)))} )
      
      new_b <- b_list$b
      
      if(any(is.na(new_b))){
        # print("new_b issue?")
        b <- rep(NA,length(b))
        converged <- FALSE
        break
      }
      
      inner_iter <- c(inner_iter,b_list$iter_count)
      
      step_size <- 1
      change <- new_b - b
      old_change <- change
      temp_b <- rep(0,length(b))
      active_set <- which(abs(new_b)>0)
      active_set <- 1:length(b)
      temp_b[-c(active_set)] <- 0
      temp_b[active_set] <- (b+change)[active_set]
      old_obj <- new_obj
      
      new_loglik <-  -1/n*loglik_new(temp_b,wS,wO,xO,yO)
      penalty_sum <- 0
      for(g in 1:max(group)){
        z_norm <- sqrt(sum(temp_b[group==g]**2))
        penalty_sum <- penalty_sum + penalty_fun(z_norm,lam*group_mult[g]*penalty.factors[g],gamma[l])
      }
      new_obj <- new_loglik + penalty_sum
      if(is.nan(new_loglik)){
        # print("new loglik issue?")
        b <- rep(NA,length(b))
        converged <- FALSE
        break
      }
      decrease=TRUE
      while(new_obj > old_obj){
        if(backtrack_count > 29){
          # print("false decrease1")
          decrease=FALSE
          break
        }
        backtrack_count <- backtrack_count + 1
        step_size <- step_size/2
        change <- change/2
        temp_b[active_set] <- (b+change)[active_set]
        penalty_sum <- 0
        for(g in 1:max(group)){
          z_norm <- sqrt(sum(temp_b[group==g]**2))
          penalty_sum <- penalty_sum + penalty_fun(z_norm,lam*group_mult[g]*penalty.factors[g],gamma[l])
        }
        new_loglik <-  -1/n*loglik_new(temp_b,wS,wO,xO,yO)
        new_obj <- new_loglik + penalty_sum
      }
      total_iter <- total_iter+1
      backtrack <- c(backtrack,backtrack_count)
      if(decrease==FALSE){
        # print("false decrease")
        if(max(abs(old_change)) > tol){
          converged=FALSE
        } else{
          converged=TRUE
        }
        break
      }
      #print(c(l,total_iter,tail(b,1),backtrack_count))
      
      if(new_obj < old_obj){
        b <- temp_b
      }
      
      # if(max(abs(b - old_b)) < tol){
      #   # print("converged?")
      #   converged <- TRUE
      # }
      
      if(abs(new_obj - old_obj)/(1 + abs(old_obj)) < eps){
        # print("converged2?")
        converged <- TRUE
      }
      if(converged == TRUE){
        break
      }
      
      if(total_iter > 10){
        if(sum(abs(b)>0)<5){
          converged=TRUE
          break
        }
      }
      
    }
    output_b[,l] = b
    if(converged ==TRUE){
      if(abs(tail(b,1)) < atanh(0.99)){
        new_init_b <- b
      }
    }
    iter_list[l] <- total_iter
    converged_list[l] <- converged
    damping_list[l] <- damping
    if(length(backtrack)>0){
      backtrack_list[l,] <- c(sum(backtrack),median(backtrack),
                              max(backtrack),sum(backtrack>0))
    } else{
      backtrack_list[l,] <- rep(NA, 4)
    }
    if(length(inner_iter)>0){
      inner_iter_list[l,] <- c(sum(inner_iter),median(inner_iter),
                               max(inner_iter),min(inner_iter))
    } else{
      inner_iter_list[l,] <- rep(NA, 4)
    }
  }
  return(list(beta = output_b, iterations = iter_list, converged = converged_list, backtrack = backtrack_list, damping=damping_list, inner_iter=inner_iter_list))
}

my_gdfit_inner <- function(b,group,group_mult,penalty.factors,thresh_fun,lam,gamma,
                           hess,hesseig_0,hesseig_1,n,tol,max_iter,grad){
  # r <- pseudoY - pseudoX %*% b
  r <- -1*grad
  total_iter <- 0
  new_b <- b
  for(m in 1:max_iter){
    total_iter = total_iter + 1
    maxchange = 0
    for(j in which(group==0)){
      # shift = 1/(n * hesseig_0[j]) * sum(pseudoX[,j] * r)
      shift = 1/(n * hesseig_0[j]) * r[j]
      new_b[j] = shift + b[j]
      # r = r - shift * pseudoX[,j]
      r <- r - shift * hess[,j]
      # print(c(max(abs(shift - shift2)),max(abs(pseudoX%*%r - r_test))))
      if(abs(shift) > maxchange){
        maxchange = abs(shift)
      }
    }
    
    for(g in 1:max(group)){
      j_cols <- which(group==g)
      lam_temp <- lam * group_mult[g]
      lam_temp = lam_temp * penalty.factors[g]
      list_temp <- my_gd(b, hess, r, j_cols, n, thresh_fun, lam_temp, gamma,hesseig_1[g])
      new_b[j_cols] = list_temp$b[j_cols]
      r = list_temp$r
      if(list_temp$maxchange > maxchange){
        maxchange = list_temp$maxchange
      }
    }
    b <- new_b
    
    if(maxchange < tol){
      break
    }
  }
  return(list(b=b,iter_count=m))
}
my_gd <- function(b, hess, r, j_cols, n, thresh_fun, lam, gamma,dhess){
  a <- b
  #Xj <- X[,j_cols,drop=FALSE]
  #z <- 1/(n*dhess) * crossprod(Xj,r) + a[j_cols]
  z <- 1/(n*dhess) * r[j_cols] + a[j_cols]
  z_norm <- sqrt(sum(z**2))
  pen <- thresh_fun(z_norm,lam,gamma,dhess)
  #pen2 <- thresh_fun(sqrt(sum(z2**2)),lam,gamma,dhess)
  maxchange <- 0
  if((pen != 0) || any(a[j_cols]!=0)){
    b[j_cols] = pen * z / z_norm
    shift <- b[j_cols] - a[j_cols]
    # r = r - Xj %*% as.matrix(shift,ncol=1)
    r = r - hess[,j_cols] %*% as.matrix(shift,ncol=1)
    maxchange = max(abs(shift))
  }
  return(list(b=b, r=r, maxchange=maxchange))
}

lasso_thresh <- function(z,lam,gamma,dhess=1){
  return(ifelse(z > lam/dhess, z - lam/dhess, 0))
}

scad_obj <- function(u, z, lam, gamma, dhess=1){
  if(u < lam){
    penalty <- lam*u
  } else if(u < gamma*lam){
    penalty <- 1/(2*(gamma-1)) * (2*gamma*lam*u - u**2 - lam**2)
  } else{
    penalty <- (gamma+1)*(lam^2)/2
  }
  obj <- 0.5 * (u-z)**2 + penalty/dhess
  return(obj)
}

mcp_obj <- function(u, z,lam,gamma, dhess=1){
  # if(u < gamma*lam){
  #   penalty <- lam*u - u**2/(2*gamma)
  # } else{
  #  penalty <- 0.5 * gamma * lam**2
  # }
  penalty <- ifelse(u < gamma*lam, lam*u - u**2/(2*gamma), 0.5 * gamma * lam**2)
  
  obj <- 0.5 * (u-z)**2 + penalty/dhess
  return(obj)
}

scad_thresh <- function(z,lam,gamma, dhess=1){
  
  if(dhess*(gamma+1) < 1){
    if(z < lam*sqrt((gamma+1)/dhess)){
      return(0)
    }
    return(z)
  }

  if(dhess*(gamma-1) < 1){
    if(z < lam/dhess){
      return(0)
    } else if(z < lam/2 * (gamma + 1 + 1/dhess)){
      return(z - lam/dhess)
    }
    return(z)
  }
  
  if(z < lam/dhess){
    prox1 <- 0
    return(prox1)
  } else if(z < lam*(1 + 1/dhess) ){
    prox1 <- z - lam/dhess
  } else if(z < gamma*lam){
    prox1 <- (z - (gamma*lam/((gamma - 1)*dhess)  )) / (1 - 1/((gamma-1)*dhess)  )
  } else{
    prox1 <- z
  }
  # prox <- c(prox1, 0, lam*(1 + 1/dhess), gamma*lam)
  # 
  # obj <- rep(0,4)
  # obj[1] <- scad_obj(prox[1],z,lam,gamma,dhess)
  # obj[2] <- scad_obj(prox[2],z,lam,gamma,dhess)
  # obj[3] <- scad_obj(prox[3],z,lam,gamma,dhess)
  # obj[4] <- scad_obj(prox[4],z,lam,gamma,dhess)
  # ind <- which.min(obj)
  # prox <- prox[ind]
  
  return(prox1)
}

mcp_thresh <- function(z,lam,gamma,dhess=1){
  if(gamma*dhess<1){
    if(z < lam*sqrt(gamma/dhess)){
      return(0)
    }
    return(z)
  }
  
  if(z < lam/dhess){
    prox1 <- 0
    return(prox1)
  } else if(z < gamma*lam){
    prox1 <- (z- lam/dhess)/(1 - 1/(gamma*dhess) )
  } else{
    prox1 <- z
  }
  # prox <- c(prox1,0,lam/dhess,gamma*lam)
  # obj <- mcp_obj(prox,z,lam,gamma,dhess)
  # 
  # ind <- which.min(obj)
  # prox <- prox[ind]
  return(prox1)
}

sica_thresh <- function(z,lam,gamma,dhess=1){
  b = 2*gamma - z
  c = gamma**2 - 2*gamma*z
  d = lam/dhess * gamma*(gamma+1) - gamma**2 * z
  root = polyroot(c(d,c,b,1))
  
  prox = Re(root)[abs(Im(root))<10^(-10)]
  prox <- c(prox[prox > 0],0)
  if(length(prox) > 1){
    obj <- sica_obj(prox,z,lam,gamma,dhess)
    prox <- prox[which.min(obj)]
  }
  
  return(prox)
}

selo_thresh <- function(z,lam,gamma,dhess=1){
  
  b = 3*gamma - 2*z
  c = gamma**2 - 3*gamma*z
  d = lam/dhess * gamma / log(2) - gamma**2 * z
  root = polyroot(c(d,c,b,2))
  
  prox = Re(root)[abs(Im(root))<10^(-10)]
  prox <- c(prox[prox > 0],0)
  if(length(prox) > 1){
    obj <- selo_obj(prox,z,lam,gamma,dhess)
    prox <- prox[which.min(obj)]
  }
  
  return(prox)
}

sica_obj <- function(u,z,lam,gamma,dhess=1){
  penalty = lam * (gamma+1)*u/(gamma+u)
  obj <- 0.5 * (u-z)**2 + penalty/dhess
  return(obj)
}

selo_obj <- function(u,z,lam,gamma,dhess=1){
  penalty <- lam/log(2) * log(1 + u/(u + gamma))
  obj <- 0.5 * (u - z)**2 + penalty / dhess
  return(obj)
}

cycbar_obj <- function(u,z,lam,gamma,dhess=1){
  penalty <- ifelse(u < sqrt(lam),2*u*sqrt(lam) - 0.5 * u**2,1.5*lam - 0.5*lam*log(lam) + lam*log(u))
  obj <- 0.5 * (u-z)**2 + penalty/dhess
  return(obj)
}

cycbar_thresh <- function(z,lam,gamma,dhess=1){
  s <- z**2
  if(s > 4*lam/dhess){
    prox1 <- 0.5 * (z + sqrt(z**2 - 4*lam/dhess))
    return(prox1)
    # prox2 <- 0.5 * (z - sqrt(z**2 - 4*lam/dhess))
    # prox3 <- 0
    # prox <- c(prox1,prox2,prox3)
    # obj1 <- cycbar_obj(prox1,z,lam/dhess,gamma,1)
    # obj2 <- cycbar_obj(prox2,z,lam/dhess,gamma,1)
    # obj3 <- cycbar_obj(prox3,z,lam/dhess,gamma,1)
    # obj <- c(obj1,obj2,obj3)
    # ind <- which.min(obj)
    prox <- prox[ind]
    # if(obj1 > obj2){
    #   prox <- prox2
    # }
    
  } else{
    prox <- 0
  }
  
  return(prox)
}

lasso_pen <- function(z,lam,gamma){
  return(z*lam)
}

scad_pen <- function(z,lam,gamma){
  if(z < lam){
    return(lam*z)
  } else if(z < gamma*lam){
    return(1/(2*(gamma-1)) * (2*gamma*lam*z - z**2 - lam**2))
  } else{
    return((gamma+1)*(lam^2)/2)
  }
}

mcp_pen <- function(z,lam,gamma){
  if(z < gamma*lam){
    return(lam*z - z**2/(2*gamma))
  } else{
    return(0.5 * gamma * lam**2)
  }
}

sica_pen <- function(z,lam,gamma){
  return(lam * (gamma+1)*z/(gamma+z))
}

selo_pen <- function(z,lam,gamma){
  return(lam/log(2) * log(1 + z/(z+gamma)))
}

cycbar_pen <- function(z,lam,gamma){
  if(z < sqrt(lam)){
    return(2*z*sqrt(lam) - 0.5 * z**2)
  } else{
    return(1.5*lam - 0.5*lam*log(lam) + lam*log(z))
  }
}

loglik_new <- function(params, wS, wO, xO, yO) {
  pS = ncol(wS)
  pO = ncol(xO)
  nO = nrow(wO)
  nS = nrow(wS)
  alpha = params[1:pS]
  beta = params[(pS+1):(pS + pO)]
  #  sigma = -log(params[pS + pO + 1])
  #  rho = atanh(params[pS + pO + 2])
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
