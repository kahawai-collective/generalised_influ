#' Get first model term
#' 
#' @param fit An object of class \code{brmsfit}.
#' @return the first model term
#' @importFrom brms is.brmsfit
#' @export
#' 
get_first_term <- function(fit) {
  if (is.brmsfit(fit)) {
    f1 <- as.character(fit$formula)[1]
    f2 <- gsub("~", "+", f1)
    focus <- strsplit(f2, " \\+ ")[[1]][2]
    
  }  else if (any(class(fit) %in% c("sdmTMB", "glm", 'survreg'))){
    focus <- attr(terms(fit), "term.labels")[1]
    
  } else stop(paste(class(fit), "model class is not supported."))
  
  return(focus)
}


#' Identify the variable type
#' 
#' @param fit An object of class \code{brmsfit}.
#' @param xfocus the x
#' @param hurdle if hurdle or not
#' @return The geometric mean of the vector.
#' @export
#' 
id_var_type <- function(fit, xfocus, hurdle = FALSE) {
  
  if (!is.brmsfit(fit)) stop("fit is not an object of class brmsfit.")
  
  if (hurdle) {
    form_split <- str_split(as.character(fit$formula)[2], " \\+ ")[[1]]
    form_var <- form_split[grepl(xfocus, form_split)]
  } else {
    form_split <- str_split(as.character(fit$formula)[1], " \\+ ")[[1]]
    form_var <- form_split[grepl(xfocus, form_split)]
  }
  
  if (!str_detect(xfocus, ":")) {
    form_var <- form_var[!str_detect(form_var, ":")]
  }
  
  if (!is.numeric(fit$data[,xfocus]) & !any(grepl("\\(1 \\|", form_var))) {
    type <- "fixed_effect"
  } else if (!is.numeric(fit$data[,xfocus]) & any(grepl("\\(1 \\|", form_var))) {
    type <- "random_effect"
  } else if (is.numeric(fit$data[,xfocus]) & any(grepl("poly\\(", form_var))) {
    type <- "polynomial"
  } else if (is.numeric(fit$data[,xfocus]) & any(grepl("s\\(", form_var))) {
    type <- "spline"
  } else if (is.numeric(fit$data[,xfocus]) & any(grepl("t2\\(", form_var))) {
    type <- "spline"
  } else if (is.numeric(fit$data[,xfocus])) {
    type <- "linear"
  }
  
  return(type)
}


#' Geometric mean
#' 
#' @param a a vector.
#' @return The geometric mean of the vector.
#' @export
#' 
gmean <- function(a) {
  prod(a)^(1.0 / length(a))
}

#' Inverse logit
#' 
#' @param z a vector.
#' @return Inverse logit of the vector.
#' @export
#' 
inv_logit <- function(z) {
  1/(1+exp(-z))
}

#' Impute values for new data
#' 
#' @param z a vector.
#' @return Mean for numeric variables and mode for categorical
#' @export
#' 
mean_or_mode <- function(z) {
  if (all(is.na(z))) {
    return(z[1]) # Returns an NA of the correct class
  }
  
  if(is.numeric(z)){
    return(mean(z, na.rm = TRUE))
    } else {
      return(factor(names(sort(-table(z, useNA = "no")))[1]))
    }
}


#' extract terms from the model
#' 
#' 

get_terms <- function(fit, predictor = NULL){
  is_sdm <- inherits(fit, 'sdmTMB')
  
  if (is_sdm){
    
    if  (is.null(predictor)) stop("Argument 'predictor' is missing. Please specify 1 for the first part or 2 for the hurdle part.")
    Formula <- formula(fit)[[predictor]]
    
  } else if(inherits(fit, 'brmsfit')){
    
    Formula <- formula(fit)$formula
    
    } else{
    Formula <- formula(fit)
    
  }
  
  
  # extract terms from this formula
  terms <- stats::terms(Formula)
  terms_labels <- attr(terms, "term.labels")
  return(terms_labels)
}

#' Extract model predictions by term
#' 
#' @param fit fitted model object
#' @return A list containing preds dataframe and other stuff
#' @importFrom splines ns
#' @export
#' 
#' 
get_preds <- function(fit, raw_data = NULL, year = NULL){
  
  if (is.null(year)) {
    year <- get_first_term(fit = fit)
  }
  
  # Derive contribution of each term to response
  preds = predict(fit,
                  type='terms',
                  se.fit=
                    T)
  
  fit_df = as.data.frame(preds$fit)
  
  se.fit_df = as.data.frame(preds$se.fit)
  
  preds = cbind(fit_df, se.fit_df)
  
  names(preds) = c(paste('fit',
                         names(fit_df),
                         sep='.'),
                   paste('se.fit',
                         names(fit_df),
                         sep='.'))
  
  
  # Add raw data to it
  # For GLM it is stored in fit$data, for survreg it is not stored at all. 
  if(is.null(raw_data)) {
    raw_data <- fit$data
  } 
  
  if (is.null(raw_data) && inherits(fit, "survreg")) {
    raw_data <- eval(fit$call$data)
  }
  
  preds <- as.data.frame(bind_cols(raw_data,preds))
  
  X_raw <- model.matrix(fit)
  
  # Return a list containing everything needed for comparison and SE calculations
  list(
    preds = preds,
    V = vcov(fit),
    X_centered = sweep(X_raw, 2, colMeans(X_raw)),
    assign = attr(X_raw, "assign"),
    terms = get_terms(fit),
    year = year
  )
  
}


#' Clean and format model term labels
#' 
#' Dynamically extracts base variables from model term strings (handling backticks 
#' and mathematical wrappers), replaces specific keywords (e.g., "fyear"), 
#' replaces underscores with multiplication symbols for interactions, and capitalises the output.
#' 
#' @param terms_labels A character vector of raw term names extracted from a model object.
#' @return A character vector of cleanedterm labels.
#' @importFrom stringr str_remove_all str_replace str_replace_all str_to_sentence str_split str_detect
#' @importFrom stats as.formula
#' @export
#'
cleanup_labels <- Vectorize(function(terms_labels) {
  # Extract
  vars <- all.vars(as.formula(paste("~", str_remove_all(terms_labels, "`"))))
  
  # Clean
  clean_vars <- str_replace_all(vars, c(
    "fyear" = "fishing year",
    "effort_num" = "effort number",
    "stat_area"  = "Statistical Area",

    "_" = " "))
  
  # Collapse and capitalise
  str_replace(paste(clean_vars, collapse = " \u00D7 "), "^.", toupper)

  
}, USE.NAMES = FALSE)