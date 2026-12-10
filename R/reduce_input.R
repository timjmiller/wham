#' Reduce the years of the model
#'
#' Internal function called by \code{\link{fit_peel}} for \emph{i} in 1--\code{n.peels}.
#' Creates the input for the model peeling off \emph{i} years of data (calls \code{\link{fit_tmb}}).
#' Reduces the year dimension of all data, parameters, maps, so that one can project correctly from the peeled model.
#'
#' @param input list containing data, parameters, map, and random elements (output from \code{\link{prepare_wham_input}}). NOT from prepare_projection or project_wham
#' @param years_peeled which of input$years to peel from the model input
#' @param retro (T/F) whether this is for a retro peel (Default = TRUE)
#'
reduce_input <- function(input,years_peeled, retro = TRUE){
	
	if(input$data$n_years_proj>0) stop("cannot run wham:::reduce_input on an input for a projection")
	new <- input
	data <- new$data
	par <- new$par
	map <- new$map
	ind <- which(!(input$years %in% years_peeled))
	years <- input$years[ind]
	n_years <- length(years)
	new$years <- new$years_full <- years

	data$n_years_model <- n_years
	data$years_use <- data$years_use[ind]
	data$XSPR_R_avg_yrs <- data$XSPR_R_avg_yrs[which(data$XSPR_R_avg_yrs %in% (ind-1))]
	if(length(data$XSPR_R_avg_yrs)<1) {
		warning("Years specified to use for average recruitment in SPR-based reference points are not included in years of reduced input so all years will be used.")
		data$XSPR_R_avg_yrs <- 1:n_years - 1
	}
	# data$avg_years_ind <- data$n_years_model - input$data$n_years_model + data$avg_years_ind#shift which years to average back given the number of years to peel.
	# if(all(data$avg_years_ind<0)) data$avg_years_ind <- 1:data$n_years_model - 1 #shouldn't really ever happen
	# data$avg_years_ind <- data$avg_years_ind[which(data$avg_years_ind>=0)] #reduce if number of years used is more than the number available in the peel.

	avg_years_ind_L <- avg_years_ind_static_L <- matrix(0, data$n_years_model+1, data$n_regions) 
	for(r in 1:data$n_regions){

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_L[2:(input$data$n_years_model+1),r] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_L[1:(sum(temp>=0)+1),r] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_L[2:(input$data$n_years_model+1),r] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_L[1:(sum(temp>=0)+1),r] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

	}
	data$avg_years_ind_L <- avg_years_ind_L
	data$avg_years_ind_static_L <- avg_years_ind_static_L

	avg_years_ind_sel <- avg_years_ind_waacatch <- avg_years_ind_static_sel <- avg_years_ind_static_waacatch <- matrix(0, data$n_years_model+1, data$n_fleets) 
	for(f in 1:data$n_fleets){
		
		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_sel[2:(input$data$n_years_model+1),f] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_sel[1:(sum(temp>=0)+1),f] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
		
		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_waacatch[2:(input$data$n_years_model+1),f] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_waacatch[1:(sum(temp>=0)+1),f] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_sel[2:(input$data$n_years_model+1),f] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_sel[1:(sum(temp>=0)+1),f] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
		
		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_waacatch[2:(input$data$n_years_model+1),f] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_waacatch[1:(sum(temp>=0)+1),f] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
	}
	data$avg_years_ind_sel <- avg_years_ind_sel
	data$avg_years_ind_waacatch <- avg_years_ind_waacatch
	data$avg_years_ind_static_sel <- avg_years_ind_static_sel
	data$avg_years_ind_static_waacatch <- avg_years_ind_static_waacatch

	avg_years_ind_waassb <- avg_years_ind_mat <- avg_years_ind_move <- avg_years_ind_M <- array(0, dim = c(data$n_stocks, data$n_regions, data$n_years_model+1)) 
	avg_years_ind_static_waassb <- avg_years_ind_static_mat <- avg_years_ind_static_move <- avg_years_ind_static_M <- avg_years_ind_static_SRR <- avg_years_ind_waassb
	avg_years_ind_NAA <- array(0, dim = c(data$n_stocks, data$n_regions, data$n_ages, data$n_years_model+1)) 
	for(s in 1:data$n_stocks) for(r in 1:data$n_regions){
		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_waassb[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_waassb[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
		
		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_mat[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_mat[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_move[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_move[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_M[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_M[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		for(a in 1:data$n_ages){
			temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_NAA[s,r,a,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
			if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
			avg_years_ind_NAA[s,r,a,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
		}

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_waassb[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_waassb[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
		
		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_mat[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_mat[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_move[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_move[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_M[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_M[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.

		temp <- data$n_years_model - input$data$n_years_model + data$avg_years_ind_static_SRR[s,r,2:(input$data$n_years_model+1)] #shift which years to average back given the number of years to peel.
		if(all(temp<0)) temp <- 1:data$n_years_model - 1 #shouldn't really ever happen
		avg_years_ind_static_SRR[s,r,1:(sum(temp>=0)+1)] <- c(sum(temp>=0),temp[which(temp>=0)]) #reduce if number of years used is more than the number available in the peel.
	}
	data$avg_years_ind_waassb <- avg_years_ind_waassb
	data$avg_years_ind_mat <- avg_years_ind_mat
	data$avg_years_ind_M <- avg_years_ind_M
	data$avg_years_ind_move <- avg_years_ind_move
	data$avg_years_ind_NAA <- avg_years_ind_NAA

	data$avg_years_ind_static_waassb <- avg_years_ind_static_waassb
	data$avg_years_ind_static_mat <- avg_years_ind_static_mat
	data$avg_years_ind_static_M <- avg_years_ind_static_M
	data$avg_years_ind_static_move <- avg_years_ind_static_move
	data$avg_years_ind_static_SRR <- avg_years_ind_static_SRR


	# data$avg_years_ind_static <- data$avg_years_ind

	data$which_F_age <- data$which_F_age[ind]
	data$FXSPR_init <- data$FXSPR_init[ind]
	data$FMSY_init <- data$FMSY_init[ind]

	data$fracyr_SSB <- data$fracyr_SSB[ind,,drop=F]
	data$mature <- data$mature[,ind,,drop=F]
	data$catch_Neff <- data$catch_Neff[ind,,drop=F]
	data$agg_catch <- data$agg_catch[ind,,drop=F]
	data$agg_catch_cv <- data$agg_catch_cv[ind,,drop=F]
	data$catch_paa <- data$catch_paa[,ind,,drop=F]
	data$use_agg_catch <- data$use_agg_catch[ind,,drop=F]
	data$use_catch_paa <- data$use_catch_paa[ind,,drop=F]
	data$selblock_pointer_fleets <- data$selblock_pointer_fleets[ind,,drop=F]
	data$index_Neff <- data$index_Neff[ind,,drop=F]
	data$agg_index_cv <- data$agg_index_cv[ind,,drop=F]
	data$agg_indices <- data$agg_indices[ind,,drop=F]
	data$index_paa <- data$index_paa[,ind,,drop=F]
	data$use_indices <- data$use_indices[ind,,drop=F]
	data$use_index_paa <- data$use_index_paa[ind,,drop=F]
	data$selblock_pointer_indices <- data$selblock_pointer_indices[ind,,drop=F]
	data$fracyr_indices <- data$fracyr_indices[ind,,drop=F]
	data$waa <- data$waa[,ind,,drop=F]
	data$selblock_years <- data$selblock_years[ind,,drop=F]
	data$n_years_selblocks <- apply(data$selblock_years,2,sum)

	data$keep_C <- data$keep_C[ind,,drop=F]
	data$keep_I <- data$keep_I[ind,,drop=F]
	data$keep_Cpaa <- data$keep_Cpaa[,ind,,drop=F]
	data$keep_Ipaa <- data$keep_Ipaa[,ind,,drop=F]
	data$catch_pos <- data$catch_pos[ind,,drop = FALSE]
	data$index_pos <- data$index_pos[ind,,drop = FALSE]
	data$catch_effort <- data$catch_effort[ind,,drop = FALSE]
	data$index_effort <- data$index_effort[ind,,drop = FALSE]

  use_cv_re <- list(fleet = data$catch_cv_use_re, index = data$index_cv_use_re)
  if(any(unlist(use_cv_re))){
  	n <- c(data$n_fleets, data$n_indices)
	  cv_repars_map <- list(fleet = matrix(map$catch_cv_repars,n[1],3), index = matrix(map$index_cv_repars,n[2],3))
	  agg_obs_model <- list(fleet = data$catch_model, index = data$index_model)
	  obs_pos <- list(fleet = data$catch_pos, index = data$index_pos)
  	n_cv_re <- c(fleet = 0, index = 0)
  	cv_re <- list(fleet = par$catch_cv_re, index = par$index_cv_re)
    #if no missing CVs, then don't estimate cv model.
    for(i in c("fleet", "index")) for(j in n[i]) {
    	if(use_cv_re[[i]][j] && !(sum(obs_pos[[i]][,j] == 0) && agg_obs_model[[i]][j] %in% 6:13)) {
		  	use_cv_re[[i]][j] <- 0
   			cv_repars_map[[i]][j,] <- NA 
   		} else{ 
		  	n_cv_re[i] <- n_cv_re[i] + sum(obs_pos[[i]][,j] == 0)
 	   	}
		}
	  cv_re <- list(fleet = rep(0,n_cv_re[1]), index = rep(0,n_cv_re[2]))
	  par[c("catch_cv_re", "index_cv_re")] <- cv_re[lnms]
	  data[c("catch_cv_use_re", "index_cv_use_re")] <- use_cv_re[lnms]
	  map[c("catch_cv_repars","index_cv_repars")] <- lapply(cv_repars_map[lnms], factor)
	}

	if(!is.null(map$q_re)) {
		tmp <- par$q_re
		tmp[] <- as.integer(map$q_re)
		map$q_re <- factor(tmp[ind,])	
	}
	par$q_re <- par$q_re[ind,,drop=F]

	if(!is.null(map$mu_re)) {
		tmp <- par$mu_re
		tmp[] <- as.integer(map$mu_re)
		map$mu_re <- factor(tmp[,,,ind,,])	
	}
	par$mu_re <- par$mu_re[,,,ind,,,drop=F]

	if(!is.null(map$M_re)) {
		tmp <- par$M_re
		tmp[] <- as.integer(map$M_re)
		map$M_re <- factor(tmp[,,ind,])	
	}
	par$M_re <- par$M_re[,,ind,,drop=F]
	
	if(!is.null(map$log_NAA)) {
		tmp <- par$log_NAA
		tmp[] <- as.integer(map$log_NAA)
		map$log_NAA <- factor(tmp[,,utils::head(ind,n_years-1),])	
	}
	par$log_NAA<- par$log_NAA[,,utils::head(ind,n_years-1),,drop = F] 
	
	if(!is.null(map$L_re)) {
		tmp <- par$L_re
		tmp[] <- as.integer(map$L_re)
		map$L_re <- factor(tmp[ind,])	
	}
	par$L_re <- par$L_re[ind,,drop=F]
	
	if(!is.null(map$selpars_re)){
		tmp <- par$selpars_re
		tmp[] <- as.integer(map$selpars_re)
		map$selpars_re <- factor(tmp[,ind,]) #n_selblocks x n_years x n_ages
  }
  par$selpars_re <- par$selpars_re[,ind,,drop=F]

	map$F_pars <- par$F_pars <- par$F_pars[ind,,drop=F]
	map$F_pars[] <- 1:(length(ind)*data$n_fleets)
	map$F_pars <- as.factor(map$F_pars)

  dims <- dim(par$q_re)
  dims[2] <- data$n_years_model + data$n_years_proj
  tmp <- matrix(0, nrow = data$n_years_model + data$n_years_proj, ncol = NCOL(par$q_re))
  tmp[1:data$n_years_model,] <- par$q_re[1:data$n_years_model,]
  par$q_re <- tmp

	new$par <- par
	new$map <- map
	new$data <- data

	#adjust Ecov dimensions
	if(!is.null(new$options$ecov)){
		ecov <- new$options$ecov
		if(retro) ind_E <- which(ecov$year < min(years_peeled))
		else ind_E <- which(!(ecov$year %in% years_peeled))
	  ecov$year <- ecov$year[ind_E]
		ecov$mean <- ecov$mean[ind_E,,drop=F]
		ecov$use_obs <- ecov$use_obs[ind_E,,drop=F]
		if(is.list(ecov$logsigma)) if(is.matrix(ecov$logsigma[[1]])){
			ecov$logsigma[[1]] <- ecov$logsigma[[1]][ind_E,,drop = FALSE]
		}
		if(is.matrix(ecov$logsigma)) ecov$logsigma <- ecov$logsigma[ind_E,,drop = FALSE]
		new <- set_ecov(new,ecov)
		#else set_ecov should define the pars correctly
	}

	#reset the obs_vec
	new$by_pwi <- TRUE #needed to check age ranges of age comp
	new <- set_osa_obs(new)
	new$by_pwi <- NULL
	return(new)

}