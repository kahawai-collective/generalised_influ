#' Get the unstandardised indices
#' 
#' @param fit An object of class \code{brmsfit}.
#' @param year The year or time label (e.g. year, Year, fishing_year, etc).
#' @param rescale How to re-scale the series. Choose from "raw" to retain the raw unstandardised series, or a number to re-scale by. 
#' @param predictor =1 or =2 if a hurdle model is used. If NULL, combined index will be returned.
#' @return a \code{data.frame} or a \code{ggplot} object.
#' @import dplyr
#' @export
#' 
get_unstandardised <- function(fit, year = NULL, rescale = 1, predictor = NULL) {
  
  if  (!any(class(fit) %in% c("sdmTMB", "glm", "brmsfit", "survreg"))) stop("This model class is not supported.")
  
  is_sdm <- inherits(fit, 'sdmTMB')
  
  if (is.null(year)) {
    year <- get_first_term(fit = fit)
  }
  
  if(inherits(fit, 'brmsfit')){
    
    response_name <- formula(fit)$formula[[2]]  # 2 is a position of response variable in formulas
    observed <- fit$data[[response_name]]
    
  } else if (is_sdm){
    
    observed <- fit$response[,1]
    observed_pos <- fit$response[,2]
    
  } else if (inherits(fit, "glm")){
    
    observed <- fit$y
    
  } else if (inherits(fit, "survreg")){
    
    observed <- fit$y
    observed <- as.numeric(observed[,1])
    
  }
  
  year_vec <- model.frame(fit)[[year]]
  
  
  
  # (1) Binomial component only
  if (!is.null(fit$family$family) && any(fit$family$family %in% c("bernoulli", "binomial") | grepl("hurdle", fit$family$family))) {
    
    indices_bin <- aggregate(list(unstan_prob=observed),                        # derive mean by year
                             list(level=year_vec),
                             mean) %>%
      mutate(unstan = exp(log(unstan_prob)-mean(log(unstan_prob))))         # derive ratio of each index to its geo mean (relative index)
    
    indices <-indices_bin %>% rename(unstan_unscaled = unstan_prob)
    
    # (2) sdmTMB model: Add positive component and combine  
    if(is_sdm){
      indices_pos <- aggregate(list(unstan=log(observed_pos)),                        # derive mean by year
                               list(level=year_vec),
                               mean, 
                               na.rm = TRUE) %>%                                    #removing NA values in positive model
        mutate(unstan = exp(unstan-mean(unstan)))
      indices_comb <- left_join(indices_bin, indices_pos, by = "level", suffix = c("_bin", "_pos")) %>%
        mutate(unstan_combined = unstan_bin * unstan_pos)           
      #assign binomial, positive or combined index depending on 'predictor' param
      indices <- if (is.null(predictor)) {
        indices_comb
      } else {
        switch(as.character(predictor),
               "1" = indices_bin,
               "2" = indices_pos,
               stop("Invalid predictor value")
        )
      }
    }
    
    
    } else {
    
    # (3) Positive component only
    logged <- any(grepl('log', deparse(formula(fit)[[2]]), fixed = TRUE))

    if(logged) log_observed = observed else log_observed = log(observed)
    
    indices <- aggregate(list(unstan_pos=log_observed),                        # derive mean by year
                         list(level=year_vec),
                         mean) %>%
      mutate(unstan = exp(unstan_pos-mean(unstan_pos)))  %>%             # derive ratio of each index to its geo mean (relative index)
      select(-unstan_pos)
    
  }
  
  
  return(indices)
}


#_____________________________________________________________________________
# Draft approach for binomial index where index is predicted from the model at modes for factors 18.02.2026
#_____________________________________________________________________________

# # GLMs
# 
# # Extract covariance matrix
# V <- summary(fit)$cov.scaled
# 
# # Extract model coeffs
# cfs <- coefficients(fit)
# 
# # Create draws of model coeffs
# beta_draws <- mvtnorm::rmvnorm(1000,cfs,V)
# 
# # Force the levels in newdata to match the levels in raw_data
# for (col_name in names(newdata)) {
#   if (is.factor(raw_data[[col_name]])) {
#     newdata[[col_name]] <- factor(newdata[[col_name]], 
#                                   levels = levels(raw_data[[col_name]]))
#   }
# }
# 
# # Model matrix for new data
# X <- model.matrix(delete.response(terms(fit)), data = newdata)
# 
# # Predicted response for new data
# draws <- beta_draws %*% t(X)
# 
# # Bring to log-scale for binomial component
# if (!is.null(fit$family$family) && any(fit$family$family %in% c("bernoulli", "binomial"))){
#   draws <- log(inv_logit(draws))
# }
# 
# # Prepare df for index derivation
# colnames(draws) <- yrs
# 
# draws %<>%
#   as.data.frame() %>%
#   mutate(.iteration = row_number()) %>%
#   pivot_longer(cols = -.iteration,
#                names_to = 'level',
#                values_to = '.value') 



#________________________________________________________________________________________________________________
#' Extract and Combine Standardized Indices from Multiple Model Classes
#'
#' @description
#' A unified interface to extract temporal indices from \code{sdmTMB}, \code{glm}, 
#' \code{brmsfit}, and \code{survreg} models. This function specifically handles 
#' "Hurdle" or "Delta" structures by combining binomial (occurrence) and 
#' positive (magnitude) components into a single "Combined" expected value index, 
#' standardised by the geometric mean.
#'
#' @param fit A model object of class \code{sdmTMB}, \code{glm}, \code{brmsfit}, or \code{survreg}.
#' @param hurdle_fit Optional. A separate model object (e.g., a binomial GLM) if 
#'   the primary \code{fit} only represents the positive component of a delta model.
#' @param year Character string naming the temporal variable (e.g., "year"). 
#'   If \code{NULL}, the function attempts to automatically detect the first term.
#' @param probs Numeric vector of length 2 specifying the lower and upper quantiles 
#'   for uncertainty intervals. Defaults to \code{c(0.025, 0.975)}.
#' @param rescale Scale factor for the series. Defaults to 1.
#' @param pred_grid A \code{data.frame} for predictions. Required for \code{sdmTMB} 
#'   to define the spatial area for integration.
#' @param max_se GLM and survreg only. A year effect whose standard error on the link scale
#'   exceeds this value, or which cannot be estimated (\code{NA}), is poorly estimated and is
#'   dropped from the draws after the fit (the model and its data are not changed). This covers
#'   complete and quasi separation in the occurrence model (every or nearly every record of a year
#'   positive or zero, e.g. coefficient 15, SE 200) and indeterminate year effects in the positive
#'   model. A year dropped from the occurrence component has no standardised occurrence index and
#'   the combined index takes the positive index for it (multiplied by 1). A year dropped from the
#'   positive component has no positive or combined index. \code{NULL} switches this off. The
#'   dropped years are flagged in the column \code{variance_estimable} of the output.
#' @return A Dataframe containing indices. The column \code{variance_estimable} is \code{FALSE}
#'   for index values of years whose variance was not estimable (see \code{max_se}).
#' @importFrom stats coefficients vcov formula model.frame model.matrix delete.response terms aggregate quantile median
#' @importFrom dplyr select mutate group_by ungroup summarise across everything rename left_join bind_rows
#' @importFrom tidyr pivot_longer pivot_wider expand_grid
#' @importFrom rlang !! sym
#' @importFrom mvtnorm rmvnorm
#' @importFrom insight find_response
#' @importFrom splines ns
#' @export
#'
#'
get_index <- function(fit, hurdle_fit = NULL, year = NULL, probs = c(0.025, 0.975), rescale = 1, pred_grid = NULL,  format = 'long', max_se = 5, ...) {
  
  if  (!inherits(fit, c("sdmTMB", "glm", "survreg", "brmsfit"))) stop("This model class is not supported.")
  
  #_____________________________________________________________________________
  # Get all the necessary variables
  #_____________________________________________________________________________
  is_sdm <- inherits(fit, 'sdmTMB')
  
  # Name if first term
  if (is.null(year)) {
    year <- get_first_term(fit = fit)
  }
  # levels of fyear
  yrs <-  sort(unique(model.frame(fit)[[year]]))
  
  # number of years
  n <- length(yrs)
  
  #_____________________________________________________________________________
  #  Draw from model predictions for sdmTMB
  #_____________________________________________________________________________
  
  if(is_sdm) {
    # Spatio-temporal models 
    draws <- list()
    # Binomial Index 
    # come back to test this
    #  model <- if (length(spatiotemporal$formula)==2)  = 1
    predict_sim <- predict(fit, newdata = pred_grid, return_tmb_object = TRUE, nsim = 1000, model = 1, type = "response")
    # generate draws of indices
    # The binomial draws are on the response (probability) scale, but
    # get_index_sims() assumes log-space input by default (area_function adds
    # log(area); agg_function is sum(exp(x))), which gave sum(exp(p)) rather than
    # the sum of probabilities over the grid. Aggregate on the response scale
    # (unit cell area, as before). The positive component below is requested on
    # the link scale, so the defaults are correct there.
    draws$Binomial <- sdmTMB::get_index_sims(predict_sim, return_sims = T,
                                             area_function = function(x, area) x * area,
                                             agg_function = function(x) sum(x)) %>% # need to think about the area here
      rename(level = !!sym(year)) %>%
      mutate(level = match_year_type(level, yrs))
    
    #  Positive Index  
    predict_sim <- predict(fit, newdata = pred_grid, return_tmb_object = TRUE, nsim = 1000, model = 2)
    # generate draws of indices
    draws$Positive <- sdmTMB::get_index_sims(predict_sim, return_sims = T) %>% # need to think about the area here
      rename(level = !!sym(year)) %>%
      mutate(level = match_year_type(level, yrs))
    
    
    
  } else {
    
    # create a list to hold binomial and positive model components if they exist
    mods <- list()
    mods$Positive <- if (is.null(fit$family$family) || !any(fit$family$family %in% c("bernoulli", "binomial"))) fit
    mods$Binomial <- if (!is.null(hurdle_fit)) {
      hurdle_fit
    } else if ((!is.null(fit$family$family) && any(fit$family$family %in% c("bernoulli", "binomial")))){
      fit
    }
    
    draws <- setNames(lapply(names(mods), function(component) {
      
      this_model <- mods[[component]]
      # model data
      raw_data <- this_model$data
      
      if (is.null(raw_data) && inherits(this_model, "survreg")) {
        raw_data <- eval(this_model$call$data)
      }
      
      # Forumula
      mod_terms <- all.vars(as.formula(formula(this_model)))
      
      # name of the response variable
      response_name <- insight::find_response(this_model)
      
      #_____________________________________________________________________________
      # Create  data for prediction
      #_____________________________________________________________________________
      
      # This bit not working, return to it later. Use dplyr for now.
      
      # cols_to_keep <- setdiff(mod_terms, c(year, response_name))
      # mod_data <- raw_data [, cols_to_keep, with = FALSE]
      # 
      # # Apply mean_or_mode to each column 
      # mean_mode_row <- as.data.frame(lapply(mod_data, mean_or_mode))
      # 
      # # Expand Grid: join with the 'yrs' vector
      # grid_list <- c(list(yrs), mean_mode_row)
      # names(grid_list)[1] <- year
      # newdata <- do.call(expand.grid, c(grid_list, stringsAsFactors = FALSE))
      # 
      
      cols_to_keep <- setdiff(mod_terms, c(year, response_name))
      
      # Subset the data to only terms that are in the model
      newdata <- raw_data %>%
        dplyr::select(all_of(cols_to_keep)) %>%
        summarise(across(everything(), ~mean_or_mode(.x))) %>%
        tidyr::expand_grid(!!year := yrs)
      
      #_____________________________________________________________________________
      # Draw from model predictions for brms, GLM and survreg
      #_____________________________________________________________________________
      if (is.brmsfit(this_model)) {
        
        draws <- fitted(object = this_model, newdata = newdata, probs = c(probs[1], 0.5, probs[2]), re_formula = NA, scale = "response", summary = F)
        
        colnames(draws) <- yrs
        
        draws <- draws %>%
          as.data.frame() %>%
          mutate(.iteration = row_number()) %>%
          pivot_longer(cols = -.iteration,
                       names_to = 'level',
                       names_transform = list(level = as.factor),
                       values_to = '.value') 
        
        
      }else if(inherits(fit, c("glm", "survreg"))){
        # GLMs and Survreg. 
        
        # Extract model coeffs
        cfs <- coefficients(this_model)
        
        # Extract covariance matrix. Survreg has extra param Log(scale), we subset vcov matrix to the size fo coefficients only 
        V <- vcov(this_model)[1:length(cfs), 1:length(cfs)]
        
        # Different process for binomial component
        if (!is.null(this_model$family$family) && any(this_model$family$family %in% c("bernoulli", "binomial"))){
          
          # Year effects with a very high variance are poorly estimated (e.g. separation: all or
          # nearly all records of a year positive or zero). They are dropped from the draws after
          # the fit, see poorly_estimated_years().
          dropped <- poorly_estimated_years(cfs, V, year, yrs, max_se)
          
          rows = c(1,which(substr(row.names(V),
                                  1,
                                  nchar(year))==year))
          
          resp_name <- names(model.frame(this_model))[1]
          int <- logit(aggregate(list(unstan=this_model$model[[resp_name]]),
                                 list(level=this_model$model[[year]]),
                                 mean)$unstan)[1]
          cfs[1] <- int
          
          bin <- draw_coefs(1000, cfs, V)[,rows]
          bin <- cbind(inv_logit(bin[,1]),inv_logit(bin[,1] + bin[,2:length(yrs)]))
          colnames(bin) <- as.character(yrs)
          
          draws <- bin[, !(colnames(bin) %in% dropped), drop = FALSE]
        } else {
          # Positive model component
          
          # Create draws of model coeffs
          beta_draws <- draw_coefs(1000, cfs, V)
          dropped <- poorly_estimated_years(cfs, V, year, yrs, max_se)
          
          # Force the levels in newdata to match the levels in model_data
          mf   <- model.frame(this_model)
          xlev <- if (!is.null(this_model$xlevels)) {
            this_model$xlevels
          } else {
            stats::.getXlevels(terms(this_model), mf)
          }

          for (col_name in names(newdata)) {
            if (col_name %in% names(xlev)) {
              newdata[[col_name]] <- factor(newdata[[col_name]], 
                                            levels = xlev[[col_name]],
                ordered = is.ordered(mf[[col_name]])
                )
                           
          }
        }
          
          # Model matrix for new data
          X <- model.matrix(
            delete.response(terms(this_model)), 
            data = newdata, 
            xlev          = xlev,
            contrasts.arg = this_model$contrasts)
          
          # Predicted response for new data
          draws <- exp(beta_draws %*% t(X))
          colnames(draws) <- as.character(yrs)   # not the design-matrix row names ("1", "2", ...)
          draws <- draws[, !(colnames(draws) %in% dropped), drop = FALSE]
          
          }
        
        # Rearrange df for index derivation
        if (is.null(colnames(draws))) colnames(draws) <- yrs
        
        draws <- draws %>%
          as.data.frame() %>%
          mutate(.iteration = row_number()) %>%
          pivot_longer(cols = -.iteration,
                       names_to = 'level',
                       names_transform = list(level = ~ factor(.x, levels = as.character(yrs))),
                       values_to = '.value') 
        attr(draws, "dropped") <- dropped
        
      }
      return(draws)
    }), names(mods))
  }
  
  #________________________________________________________________________________
  # Bring it all together: Derive indices normalised with geometric mean
  #_________________________________________________________________________________
  # This step is common to all models
  
  # Derive Combined index if two models exist.
  # Year effects dropped from the draws (see max_se), by component
  dropped_bin <- attr(draws[["Binomial"]], "dropped")
  dropped_pos <- attr(draws[["Positive"]], "dropped")
  if(length(draws)==2){
    # The combined index is positive x binomial for each draw. A year dropped from the binomial
    # component takes the positive index (multiplied by 1). A year dropped from the positive
    # component has no draws and no combined index.
    bin_part <- draws$Binomial[, c(".iteration", "level", ".value")]
    names(bin_part)[3] <- ".value.bin"
    draws$Combined <- dplyr::left_join(draws$Positive, bin_part, by = c(".iteration", "level")) %>%
      mutate(.value.bin = ifelse(as.character(level) %in% dropped_bin, 1, .value.bin),
             .value = .value * .value.bin) %>%
      select(-.value.bin)
    attr(draws$Combined, "dropped") <- union(dropped_bin, dropped_pos)
  }
  
  # Do geometric mean transformation to draws, then summarise each year to the
  # mean of the draws and their 2.5% / 97.5% quantiles. The point estimate is the
  # MEAN, as in ghoti's original cidx workflow (mean of 1000 draws, with these
  # quantiles as bounds), not the median: decided 2026-10-06, issue #8 point 3.
  # The long format still names the column `median` -- every consumer (cidx.csv,
  # compare_indices(), get_step(), accepted baselines already written) reads that
  # name, so the column keeps it while holding the mean.
  
  indices <- setNames(lapply(names(draws), function(idx){
    index_stan <- draws[[idx]] %>%
      
      group_by(.iteration) %>%
      mutate(
       # level = factor(level),
        rel_idx = exp(log(.value) - mean(log(.value)))
      ) %>%
      ungroup() %>%
      group_by(level, .drop = FALSE) %>%
      summarise(
        stan_unscaled = as.numeric(mean(.value)),
        stanLower_unscaled = as.numeric(quantile(.value, 0.025)),
        stanUpper_unscaled = as.numeric(quantile(.value, 0.975)),
        stan = as.numeric(mean(rel_idx)),
        stanLower = as.numeric(quantile(rel_idx, 0.025)),
        stanUpper = as.numeric(quantile(rel_idx, 0.975))
      ) %>%
      mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x)))
    if (is.factor(draws[[idx]]$level)) index_stan <- index_stan[!is.na(index_stan$level), ]
    
    # Unstan indices
    if (idx != 'Combined'){
      predictor = ifelse(idx=='Binomial', 1, 2)
      this_model <- if (is_sdm) fit else mods[[idx]]
      indices <- get_unstandardised(fit = this_model, predictor = predictor)
      
      # merge unstan andf stan indices
      indices <- indices %>%
        left_join(index_stan,  by = 'level')
    } else { indices <- index_stan}
    return(indices)
  } ), names(draws))
  
  
  indices_wide <- bind_rows(indices, .id = "Index")
  
  # Variance flag: FALSE for the years whose variance was not estimable. Where such a year still
  # has a value (the combined index, which takes the positive index for a year dropped from the
  # occurrence component) its interval understates the true uncertainty. The values and intervals of
  # the dropped component itself are NA.
  dropped_by <- list(Binomial = dropped_bin, Positive = dropped_pos,
                     Combined = union(dropped_bin, dropped_pos))
  indices_wide$variance_estimable <- !vapply(seq_len(nrow(indices_wide)), function(i)
    as.character(indices_wide$level[i]) %in% dropped_by[[indices_wide$Index[i]]], TRUE)
  
  if(format == 'wide'){
  return(indices_wide)
  }
  else{
    indices_long <- indices_wide %>%
      pivot_longer(
        cols = -c(level, Index, variance_estimable),
        names_to = c("is_stan", "stat", "is_scaled"),
        names_pattern = "^(stan|unstan)(Lower|Upper)?_?(unscaled)?$",
        values_drop_na = TRUE
      ) %>%
      mutate(
        stat = ifelse(stat == "" , "mean", stat),
        is_scaled = (is_scaled == ""),
        is_stan = (is_stan=='stan')
        # is_stan = factor(is_stan, levels = c("stan", "unstan"), 
        #                  labels = c("Standardised", "Unstandardised"))
        
      ) %>%
      # Pivot 'mean', 'Lower' and 'Upper'
      # back into their own columns
      pivot_wider(
        names_from = stat, 
        values_from = value
      )
    return(indices_long)
  }
}

# sdmTMB::get_index_sims() returns the time column as numeric (the factor
# labels converted to numbers), whereas get_unstandardised() keeps the model's
# own type (e.g. a factor). Restore the model's type so the two can be joined
# and the output `level` matches the other model classes.
match_year_type <- function(level, yrs) {
  if (is.factor(yrs)) {
    factor(as.character(level), levels = levels(yrs))
  } else {
    level
  }
}


#' Year effects of a GLM that are poorly estimated
#'
#' @param cfs,V Coefficients and their covariance matrix.
#' @param year Name of the year variable.
#' @param yrs Year levels, the first being the baseline.
#' @param max_se Standard error (link scale) above which an effect is poorly estimated;
#'   \code{NULL} returns no years.
#' @return Character vector of the year levels (never the baseline) whose effect is \code{NA} or has
#'   a standard error above \code{max_se}.
#' @keywords internal
poorly_estimated_years <- function(cfs, V, year, yrs, max_se = 5) {
  if (is.null(max_se)) return(character())
  lv <- as.character(yrs)[-1]
  nm <- paste0(year, lv)
  se <- sqrt(diag(V))
  names(se) <- names(cfs)
  bad <- vapply(nm, function(n) !n %in% names(cfs) || is.na(cfs[[n]]) || !is.finite(se[[n]]) || se[[n]] > max_se, TRUE)
  if (!is.na(se[1]) && is.finite(se[1]) && se[1] > max_se)
    warning("The baseline year (intercept) is poorly estimated (SE ", signif(se[1], 3),
            "), so the other year effects are too. It cannot be dropped without refitting; ",
            "the index is unchanged for this component.", call. = FALSE)
  lv[bad]
}

#' Draw coefficient vectors, skipping coefficients that could not be estimated
#'
#' Aliased coefficients (\code{NA}) contribute zero, as in \code{predict()}.
#' @keywords internal
draw_coefs <- function(n, cfs, V) {
  ok <- !is.na(cfs)
  out <- matrix(0, n, length(cfs), dimnames = list(NULL, names(cfs)))
  out[, ok] <- mvtnorm::rmvnorm(n, cfs[ok], V[ok, ok, drop = FALSE])
  out
}
