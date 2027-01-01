
library(dplyr)
library(stringr)
library(IsoplotR)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(showtext)


setwd("~/GitHub/Sed_Hematite_UPb")

##### Functions ####
splt_data <- function(df, sample, prop) {
  # Create a new column 'sample_grp' by stripping the trailing underscore and digits
  df <- df %>% mutate(sample_grp = str_remove(X, "_\\d+$"))
  
  if (prop) {
    samp <- df %>%
      filter(sample_grp == sample) %>%
      select(
        `X238U.206Pb` = "Final.U238.Pb206_mean",
        `X238U.206Pb.2SE.prop.` = "Final.U238.Pb206_2SE.prop.",
        `X207Pb.206Pb` = "Final.Pb207.Pb206_mean",
        `X207Pb.206Pb.2SE.prop.` = "Final.Pb207.Pb206_2SE.prop.",
        `Err.Corr.7.6.v.8.6` = "rho.207Pb.206Pb.v.238U.206Pb"
      ) %>%
      #distinct() %>%
      na.omit()
    return(read.data(samp, method = "U-Pb", format = 2, ierr = 2))
  } else {
    samp <- df %>%
      filter(sample_grp == sample) %>%
      select(
        `X238U.206Pb` = "Final.U238.Pb206_mean",
        `X238U.206Pb.2SE.int.` = "Final.U238.Pb206_2SE.int.",
        `X207Pb.206Pb` = "Final.Pb207.Pb206_mean",
        `X207Pb.206Pb.2SE.int.` = "Final.Pb207.Pb206_2SE.int.",
        `Err.Corr.7.6.v.8.6` = "rho.207Pb.206Pb.v.238U.206Pb"
      ) %>%
      #distinct() %>%
      na.omit()
    return(read.data(samp, method = "U-Pb", format = 2, ierr = 2))
  }
}

## This function produces summary data prior to filtering 
get_spread_report <- function(df, name_filter) {
  df <- df %>%
    mutate(sample_grp = str_remove(X, "_\\d+$")) %>%
    filter(str_detect(X, name_filter))
  
  report_list <- list()
  
  for (sg in unique(df$sample_grp)) {
    df_sub <- df %>% filter(sample_grp == sg)
    
    # Skip groups with 2 points or fewer
    if (nrow(df_sub) <= 2) next
    
    # Spread Calculations
    p_low_u  <- df_sub[which.min(df_sub$Final.U238.Pb206_mean), ]
    p_high_u <- df_sub[which.max(df_sub$Final.U238.Pb206_mean), ]
    mean_x   <- mean(df_sub$Final.U238.Pb206_mean, na.rm = TRUE)
    mean_y   <- mean(df_sub$Final.Pb207.Pb206_mean, na.rm = TRUE)
    
    abs_u_spread  <- abs(p_high_u$Final.U238.Pb206_mean - p_low_u$Final.U238.Pb206_mean)
    abs_pb_spread <- abs(p_high_u$Final.Pb207.Pb206_mean - p_low_u$Final.Pb207.Pb206_mean)
    
    age_val <- mswd_val <- ci_val <- pb_int <- NaN
    
    tryCatch({
      grain_data <- splt_data(df, sg, prop = FALSE)
      indiv_age  <- age(grain_data, method = "U238-Pb206", 
                        type = 3, common.Pb = 0, isochron = TRUE, oerr = 2)
      
      if (!is.null(indiv_age$par)) {
        age_val  <- as.numeric(indiv_age$par['t'])
        ci_val   <- as.numeric(indiv_age$err[2, 't'])
        pb_int   <- as.numeric(indiv_age$par['76i'])
        mswd_val <- as.numeric(indiv_age$mswd)
      }
    }, error = function(e) {})
    
    report_list[[sg]] <- data.frame(
      Sample_Name = sg,
      U_Pb_Abs_Spread = round(abs_u_spread, 4),
      Pb_Pb_Abs_Spread = round(abs_pb_spread, 4),
      U_Pb_Pct_Spread  = round((abs_u_spread/mean_x)*100, 2),
      Pb_Pb_Pct_Spread = round((abs_pb_spread/mean_y)*100, 2),
      
      # Updated logic: returns "Negative" if y decreases as x increases
      Valid_Slope = ifelse(p_high_u$Final.Pb207.Pb206_mean < p_low_u$Final.Pb207.Pb206_mean, 
                           "Negative", "Positive"),
      
      n_points = nrow(df_sub),
      age = age_val, mswd = mswd_val, ci = ci_val, pb_intercept = pb_int,
      stringsAsFactors = FALSE
    )
  }
  return(bind_rows(report_list))
}

elbow_plot <- function(report_df, name, type = "Pb", scale = "relative", pos_slope = FALSE) {
  

  plot_data <- report_df %>%
    filter(!is.na(age), !is.na(ci), age > 0) %>%
    mutate(rel_error_pct = (ci / age))
  

  if (!pos_slope) {
    plot_data <- plot_data %>% filter(Valid_Slope == "Negative")
  }
  

  if (type == "U") {
    prefix <- "U/Pb"
    if (scale == "relative") {
      x_col <- "U_Pb_Pct_Spread"
      x_label <- "Normalized U/Pb Spread (%)"
    } else {
      x_col <- "U_Pb_Abs_Spread"
      x_label <- expression("Absolute" ~ {}^238 * U / {}^206 * Pb ~ "Spread")
    }
  } else if (type == "Pb") {
    prefix <- "Pb/Pb"
    if (scale == "relative") {
      x_col <- "Pb_Pb_Pct_Spread"
      x_label <- expression("Relative" ~ {}^207 * Pb / {}^206 * Pb ~ "Spread")
    } else {
      x_col <- "Pb_Pb_Abs_Spread"
      x_label <- expression("Absolute" ~ {}^207 * Pb / {}^206 * Pb ~ "Spread")
    }
  } else {
    stop("Type must be 'U' or 'Pb'")
  }
  if (scale== 'relative'){
    scale_txt<-'Relative'
  }else{scale_txt<-'Absolute'}
  p <- ggplot(plot_data, aes(x = .data[[x_col]], y = rel_error_pct)) +
    geom_point(aes(size = n_points, color = Valid_Slope), alpha = 0.7) +
    scale_color_manual(values = c("Negative" = "#2c7bb6", "Positive" = "#d7191c")) +
    theme_bw() +
    labs(
      title = paste("Single Grain Isochron Precision vs.", prefix, scale_txt, "Spread"),
      x = x_label,
      y = "Relative Age Error (95% CI / Age)",
      size = "n points",
      color = "Slope"
    ) + theme(plot.title = element_text(face = "bold"))
  

  if (!pos_slope) {
    p <- p + guides(color = "none")
  }
  
  return(p)
}

audit_thrs <- function(report_df, start, end, step, 
                       type = "Pb", scale = "relative", 
                       precision_limit = c(0.1, 0.25, 0.5)) {
  
  if (type == "U") {
    x_col <- if (scale == "relative") "U_Pb_Pct_Spread" else "U_Pb_Abs_Spread"
  } else {
    x_col <- if (scale == "relative") "Pb_Pb_Pct_Spread" else "Pb_Pb_Abs_Spread"
  }
  
  threshold_steps <- seq(from = start, to = end, by = step)
  
  # Compute relative error once, drop unusable rows once
  base_df <- report_df %>%
    filter(!is.na(age), !is.na(ci)) %>%
    mutate(.rel_err = ci / age)
  
  results <- lapply(threshold_steps, function(t) {
    passed_data  <- base_df %>% filter(.data[[x_col]] >= t)
    total_grains <- nrow(passed_data)
    
    row <- data.frame(threshold = t, total_grains = total_grains)
    
    # Add a grains / proportion column pair for each precision limit
    for (pl in precision_limit) {
      precise_count <- sum(passed_data$.rel_err <= pl, na.rm = TRUE)
      
      row[[paste0(pl, "_grains")]]     <- precise_count
      row[[paste0(pl, "_proportion")]] <- if (total_grains == 0) NaN else precise_count / total_grains
    }
    
    row
  })
  
  bind_rows(results)
}


plot_audit_results <- function(audit_df, type = "Pb", scale = "relative",
                               palette = "viridis") {
  
  if (type == "Pb") {
    iso_math <- bquote(""^207*Pb/""^206*Pb)
  } else {
    iso_math <- bquote(""^238*U/""^206*Pb)
  }
  
  scale_txt   <- if (scale == "relative") "Relative (%)" else "Absolute"
  x_lab_final <- bquote("Threshold (" * .(scale_txt) ~ .(iso_math) * ")")
  
  # Detect every "<limit>_proportion" column, however many were passed to audit_thrs
  prop_cols <- grep("_proportion$", names(audit_df), value = TRUE)
  if (length(prop_cols) == 0) {
    stop("No '*_proportion' columns found in audit_df. Was it created by audit_thrs()?")
  }
  
  # Order legend entries numerically by precision limit
  limits     <- as.numeric(sub("_proportion$", "", prop_cols))
  prop_cols  <- prop_cols[order(limits)]
  limit_lvls <- as.character(sort(limits))
  
  plot_df <- audit_df %>%
    select(threshold, all_of(prop_cols)) %>%
    pivot_longer(cols = all_of(prop_cols),
                 names_to = "precision_limit",
                 values_to = "proportion") %>%
    mutate(precision_limit = factor(sub("_proportion$", "", precision_limit),
                                    levels = limit_lvls))
  
  p <- ggplot(plot_df, aes(x = threshold, y = proportion,
                           group = precision_limit,
                           color = precision_limit,
                           fill  = precision_limit)) +
    geom_line(linewidth = 1, na.rm = TRUE) +
    # Shape 23 = diamond with separate border (color) and fill
    geom_point(shape = 23, size = 4, color = "black", stroke = 0.8, na.rm = TRUE) +
    scale_color_viridis_d(option = palette, end = 0.9, name = "CI/Age < X") +
    scale_fill_viridis_d(option = palette, end = 0.9, name = "CI/Age < X") +
    scale_y_continuous(
      limits = c(0, 1.05),
      breaks = seq(0, 1, 0.1),
      expand = c(0, 0.02)
    ) +
    theme_bw() +
    labs(
      title = "Filtered Grains vs Threshold",
      x = x_lab_final,
      y = "Proportion of Grains"
    ) +
    theme(
      axis.title = element_text(size = 14),
      plot.title = element_text(face = "bold")
    )
  
  return(p)
}



filter_composition<- function(upb,comp,print=FALSE){
  
  filt_df<-upb%>% filter(sample_grp %in% comp$Grain)
  if(print==TRUE){
  print(unique(filt_df$sample_grp))}
  return(filt_df)
}

filter_by_spread <- function(df, thrs, name_filter, type = "U", scale = "relative") {
  
  df <- df %>%
    mutate(sample_grp = str_remove(X, "_\\d+$")) %>%
    filter(str_detect(X, name_filter))
  
  filt_list <- list()
  
  for (sg in unique(df$sample_grp)) {
    df_sub <- df %>% filter(sample_grp == sg)
    

    if (nrow(df_sub) <= 2) next
    
    # Define endpoints based on U/Pb (standard for slope check)
    p_low_u  <- df_sub[which.min(df_sub$Final.U238.Pb206_mean), ]
    p_high_u <- df_sub[which.max(df_sub$Final.U238.Pb206_mean), ]
    

    if (type == "U") {
      vals <- df_sub$Final.U238.Pb206_mean
    } else if (type == "Pb") {
      vals <- df_sub$Final.Pb207.Pb206_mean
    } else {
      stop("Type must be 'U' or 'Pb'")
    }
    

    abs_diff <- max(vals) - min(vals)
    
    if (scale == "relative") {
      actual_spread <- (abs_diff / mean(vals)) * 100
    } else if (scale == "absolute") {
      actual_spread <- abs_diff
    } else {
      stop("Scale must be 'relative' or 'absolute'")
    }
    

    if (p_high_u$Final.Pb207.Pb206_mean < p_low_u$Final.Pb207.Pb206_mean) {
      if (actual_spread >= thrs) {
        filt_list[[sg]] <- df_sub
      }
    }
  }
  
  return(bind_rows(filt_list))
}


remove_pts <- function(df, pts,print=FALSE) {
  filtered_df <- df  
  
  for (i in 1:nrow(pts)) {
    sample <- pts$grain[i]
    omit_spts <- as.character(pts$spots[i]) 
    
    rmv_spt <- as.numeric(unlist(strsplit(omit_spts, ",")))
    spts_to_remove <- paste0(sample, "_", rmv_spt)
    if(print == TRUE){
    print(spts_to_remove)}
    # Remove matching sample spots
    filtered_df <- filtered_df[!filtered_df$X %in% spts_to_remove, ]
  }
  
  return(filtered_df)
}

# This function filters grains based upon MSWD and appends the lower intercept ages and uncertainties 
mswd_filt <- function(df, prop, thrs, age_prp) {
  sample_groups <- unique(df$sample_grp)
  filt_mswd <- data.frame()
  
  for (sg in sample_groups) {
    indiv_age <- tryCatch({
      grain_data <- splt_data(df, sg, prop)
      # type=3, oerr=2 ensures the CI is pre-calculated in the $err matrix
      age(grain_data, method = "U238-Pb206", type = 3, 
          common.Pb = 0, isochron = TRUE, oerr = 2)
    }, error = function(e) { return(NULL) })
    
    if (is.null(indiv_age) || is.null(indiv_age$par)) next
    
    # Extract directly from the object
    age_val  <- as.numeric(indiv_age$par['t'])
    # In oerr=2, the second row of the error matrix is the 95% CI
    ci_val   <- as.numeric(indiv_age$err[2, 't']) 
    mswd_val <- as.numeric(indiv_age$mswd[1])
    
    # Logical Filters
    if (is.na(mswd_val) || mswd_val > thrs) next
    if (is.na(age_val) || age_val > 4000) next
    if (is.na(ci_val) || ci_val > (age_prp * age_val)) next
    
    filt_mswd <- rbind(filt_mswd, data.frame(
      sample = sg, age = age_val, mswd = mswd_val,
      ci = ci_val, stringsAsFactors = FALSE
    ))
  }
  return(filt_mswd)
}

# Thus function generates summary tables 
# This function generates summary tables 
all_summary_data <- function(df, names, comp, prop, low = 0, hi = 0.5, step = 0.005,
                             scale, type, precision_limit = c(0.1, 0.15,0.2,0.25,0.3,0.35,0.4,0.45, 0.5)) {
  
  base_df <- df %>%
    mutate(sample_grp = str_remove(X, "_\\d+$")) %>%
    filter_composition(comp = comp)
  
  summary_list <- imap(names, function(name, idx) {
    get_spread_report(base_df, name)
  })
  all_summary <- bind_rows(summary_list)
  
  audit_df <- audit_thrs(all_summary, start = low, end = hi, step = step,
                         scale = scale, type = type,
                         precision_limit = precision_limit)
  
  return(list(sum = all_summary, audit = audit_df))
}

do_filtering <- function(df, name, prop, comp, pts,
                         low_thrs, up_thrs, 
                         type, scale, mswd_cutoff, age_prop) {
  


  base_df <- df %>%
    mutate(sample_grp = str_remove(X, "_\\d+$")) %>%
    filter_composition(comp = comp) %>%
    # Omitted spots are removed first so that the spread and slope filters
    # only consider the spots used in the regression
    remove_pts(pts = pts)
  

  df_low <- base_df %>%

    filter_by_spread(name_filter = name, 
                     thrs = low_thrs, 
                     type = type, 
                     scale = scale) %>%

    mswd_filt(prop = prop, thrs = mswd_cutoff, age_prp = age_prop)
  
  df_high <- base_df %>%

    filter_by_spread(name_filter = name, 
                     thrs = up_thrs, 
                     type = type, 
                     scale = scale) %>%

    mswd_filt(prop = prop, thrs = mswd_cutoff, age_prp = age_prop)
  
  return(list(low_spread = df_low, high_spread = df_high))
}

text_ages<- function(df,txt_df,txt){
  filt_tx<-txt_df%>% filter(texture==txt)
  grains<-filt_tx$grain
  
  filt_ages<- df%>% filter(sample %in% grains)
  print(filt_ages$sample)
  return(filt_ages)
}


### This function handles the pb/age output table ##
age_table_export <- function(df, name, prop, comp, pts = NULL, min_n = 3,
                             max_age = 4540) {
  
  base_df <- df %>%
    mutate(sample_grp = str_remove(X, "_\\d+$")) %>%
    filter_composition(comp = comp) %>%
    filter(str_detect(X, name))
  
  # Manually omitted spots (optional)
  if (!is.null(pts)) base_df <- remove_pts(base_df, pts = pts)
  
  # Per-grain fit: return() here only exits this inner function
  fit_one <- function(sg) {
    grain_data <- splt_data(base_df, sg, prop)
    n_pts      <- nrow(grain_data$x)   # points actually used in the regression
    
    if (n_pts < min_n) return(NULL)
    
    indiv_age <- age(grain_data, method = "U238-Pb206", type = 3,
                     common.Pb = 0, isochron = TRUE, oerr = 2)
    
    if (is.null(indiv_age$par)) return(NULL)
    
    age_val <- as.numeric(indiv_age$par["t"])
    
    # Drop physically impossible ages (older than the Earth)
    if (is.na(age_val) || age_val > max_age) return(NULL)
    
    data.frame(
      sample       = sg,
      n            = n_pts,
      age          = age_val,
      age_ci       = as.numeric(indiv_age$err["ci", "t"]),
      pb207_206_i  = as.numeric(indiv_age$par["a0"]),
      pb207_206_ci = as.numeric(indiv_age$err["ci", "a0"]),
      mswd         = as.numeric(indiv_age$mswd[1]),
      stringsAsFactors = FALSE
    )
  }
  
  out_list <- lapply(unique(base_df$sample_grp), function(sg) {
    tryCatch(fit_one(sg), error = function(e) NULL)
  })
  
  bind_rows(out_list)
}

# Stacey & Kramers (1975) two-stage model, 207Pb/206Pb at time t (Ma), t < 3700 Ma
sk_76 <- function(t_ma) {
  l238 <- 1.55125e-4   # per Ma
  l235 <- 9.8485e-4    # per Ma
  mu2  <- 9.735
  r238_235 <- 137.88
  T2   <- 3700         # Ma, start of stage 2
  
  pb206_204 <- 11.152 + mu2 * (exp(l238 * T2) - exp(l238 * t_ma))
  pb207_204 <- 12.998 + (mu2 / r238_235) * (exp(l235 * T2) - exp(l235 * t_ma))
  pb207_204 / pb206_204
}




###### Main code body######
out_dir <- "figures/paper_fig"


#### Read in the data ##### 
upb_data <- read.csv("data/geochron/plotting/upb_data/2025_day1_fin.csv")
upb_data2 <- read.csv("data/geochron/plotting/upb_data/2025_day2_fin.csv")
upb_data3<-read.csv("data/geochron/plotting/upb_data/2025_day3_fin.csv")
upb_data4<-read.csv("data/geochron/plotting/upb_data/2025_day4_fin.csv")
upb_data5<-read.csv("data/geochron/plotting/upb_data/2025_day5.csv")
upb_data_old <- read.csv("data/geochron/plotting/upb_data/2024_dh.csv")
upb_data_old_02 <- read.csv("data/geochron/plotting/upb_data/2024_dh_02.csv")

# Grains defined as hematite or titano 
hem_grains<-read.csv("data/eds/class/total_hematite_v2.csv")
titano_grains<-read.csv("data/eds/class/total_titano_hematite_v2.csv")
hematite_grains<-unique(rbind(hem_grains,titano_grains))

# points to remove

apr_24_pts<-read.csv('data/geochron/plotting/upb_data/omit/0424_01_omit.csv',stringsAsFactors = FALSE)
apr_24_02_pts<-read.csv('data/geochron/plotting/upb_data/omit/0424_02_omit.csv',stringsAsFactors = FALSE)
day_01_pts<-read.csv('data/geochron/plotting/upb_data/omit/day01_omit.csv',stringsAsFactors = FALSE)
day_02_pts<-read.csv('data/geochron/plotting/upb_data/omit/day02_omit.csv',stringsAsFactors = FALSE)
day_03_pts<-read.csv('data/geochron/plotting/upb_data/omit/day03_omit.csv',stringsAsFactors = FALSE)
day_04_pts<-read.csv('data/geochron/plotting/upb_data/omit/day04_omit.csv')
day_05_pts<-read.csv('data/geochron/plotting/upb_data/omit/day05_omit.csv')


lra_text<-read.csv("data/geochron/plotting/grain_textures/lra01_textures.csv")
lra02_text<-read.csv("data/geochron/plotting/grain_textures/lra02_textures.csv")

brc_text<-read.csv("data/geochron/plotting/grain_textures/brc_textures.csv")
brc02_text<-read.csv("data/geochron/plotting/grain_textures/brc02_textures.csv")

bre_text<-read.csv("data/geochron/plotting/grain_textures/bre_textures.csv")


##### Define Parameters #####

prop_val=FALSE
type='Pb'
scale='absolute'
age_prop=0.5
mswd=10

hi_thrs=0.04
lo_thrs=0.015
names<-c('LRa','BRc','BRe')

##### Combine all data####
all_data<-list(upb_data,upb_data2,upb_data3,upb_data4,upb_data5,upb_data_old,upb_data_old_02)

common_cols <- Reduce(intersect, lapply(all_data, names))

big_data<-bind_rows(lapply(all_data, function(x) x[common_cols]))

pts_omit<-rbind(apr_24_pts,apr_24_02_pts,day_01_pts,day_02_pts,
                day_03_pts,day_04_pts,day_05_pts)

# Grain classification 


lr_text<-rbind(lra_text,lra02_text)
br_text<-rbind(brc_text,brc02_text)




##### Split out summary tables #####
sum_tables<-all_summary_data(big_data,names=names,prop=prop_val,comp=hematite_grains,
                             scale=scale,type=type)




##### Summary Plots ####


p<-elbow_plot(sum_tables$sum,'all_summary','Pb',"absolute")+coord_cartesian(xlim = c(0, 0.14),ylim = c(0,5.2))+
  scale_x_continuous(breaks=seq(0,0.14,by=0.02))+
  geom_vline(xintercept = 0.015, 
             linetype = "dashed", 
             color = "black", 
             linewidth = 0.8)+ 
  geom_vline(xintercept = 0.04, 
             linetype = "dashed", 
             color = "black", 
             linewidth = 0.8)+ 
  
  theme(text=element_text(family='Arial',size=14),
        axis.text.x=element_text(family='Arial',size=14, color='black'),
        axis.text.y=element_text(family='Arial',size=14, color='black'),plot.title = element_text(size=16,hjust=0.5))+
  annotate("point", x = 0.0, y = 5.1,size=10, 
           shape=21,fill='white',color='black',stroke=1.5)+
  annotate('text', x=0,0,y=5.12, label='A',family='Arial',
           fontface='bold',size=14/2.8)+
  annotate("label", 
           x = 0.02, y = 4, 
           label = 'Lower Threshold (0.015)', angle = 90, color = 'black',       
           fill = "white",size = 14/2.8, label.size = 1,label.r = unit(0, "lines") ,
           linewidth=0.5)+
  annotate("label", 
           x = 0.047, y = 4, 
           label = 'Higher Threshold (0.04)', angle = 90, color = 'black',       
           fill = "white",size = 14/2.8, label.size = 1,label.r = unit(0, "lines") ,
           linewidth=0.5)
          
p


p2<-plot_audit_results(sum_tables$audit,type = type,scale=scale)+
  coord_cartesian(xlim = c(0, 0.06),ylim = c(0.0,1))+
  geom_vline(xintercept = 0.015, 
             linetype = "dashed", 
             color = "black", 
             linewidth = 0.8) +
  geom_vline(xintercept = 0.04, 
             linetype = "dashed", 
             color = "black", 
             linewidth = 0.8) +
  theme(text=element_text(family='Arial',size=14),
        axis.text.x=element_text(family='Arial',size=14, color='black'),
        axis.text.y=element_text(family='Arial',size=14, color='black'),
        plot.title = element_text(size=16,hjust=0.5))+
        annotate("label", 
           x = 0.017, y = 0.25, 
           label = 'Lower Threshold (0.015)', angle = 90, color = 'black',       
           fill = "white",size = 14/2.8, label.size = 1,label.r = unit(0, "lines") ,
           linewidth=0.5)+
        annotate("label", 
           x = 0.0415, y = 0.25, 
           label = 'Higher Threshold (0.04)', angle = 90, color = 'black',       
           fill = "white",size = 14/2.8, label.size = 1,label.r = unit(0, "lines") ,
           linewidth=0.5)+
        annotate("point", x = 0.0, y = 0.949, size=10, 
                 shape=21,fill='white',color='black',stroke=1.5)+
      annotate('text', x=0,0,y=0.95, label='B',family='Arial',
               fontface='bold',size=14/2.8)
        


p2

combo<-p/p2
combo

showtext::showtext_auto()
ggsave(filename = file.path(out_dir, "elbow_plot_v2.pdf"), plot = combo,
       width = 10, 
       height = 12)
showtext::showtext_auto(FALSE)



##### Filtering for final export ########


lra_ages<-do_filtering(df=big_data,name='LRa',prop=prop_val,comp=hematite_grains,low_thrs = lo_thrs,up_thrs=hi_thrs, 
                       scale=scale,pts=pts_omit,age_prop =0.5 ,mswd_cutoff=mswd,type=type)

brc_ages<-do_filtering(df=big_data,name='BRc',prop=prop_val,comp=hematite_grains,low_thrs = lo_thrs,up_thrs=hi_thrs, 
                       scale=scale,pts=pts_omit,age_prop =0.5 ,mswd_cutoff=mswd,type=type)


bre_ages<-do_filtering(df=big_data,name='BRe',prop=prop_val,comp=hematite_grains,low_thrs = lo_thrs,up_thrs=hi_thrs, 
                       scale=scale,pts=pts_omit,age_prop =0.5 ,mswd_cutoff=mswd,type=type)




# Exports a per-grain age table with composition filtering ONLY.
# No Pb/Pb spread filter, no MSWD cutoff, no age/precision cutoff.

lra_table <- age_table_export(df = big_data, name = 'LRa', prop = prop_val,
                              comp = hematite_grains, pts = pts_omit)
lra_table <- lra_table %>%  mutate(sk_76= sk_76(age), .after = pb207_206_ci)

write.csv(lra_table, "data/geochron/final_tables/lra_age_table.csv",
          row.names = FALSE)

bre_table <- age_table_export(df = big_data, name = 'BRe', prop = prop_val,
                              comp = hematite_grains, pts = pts_omit)
bre_table <- bre_table %>%  mutate(sk_76= sk_76(age), .after = pb207_206_ci)

write.csv(bre_table, "data/geochron/final_tables/bre_age_table.csv",
          row.names = FALSE)

brc_table <- age_table_export(df = big_data, name = 'BRc', prop = prop_val,
                              comp = hematite_grains, pts = pts_omit)

brc_table <- brc_table %>%  mutate(sk_76= sk_76(age), .after = pb207_206_ci)

write.csv(brc_table, "data/geochron/final_tables/brc_age_table.csv",
          row.names = FALSE)


##### Export main data #####

# One set of tables per CI/Age threshold, each written to its <threshold>_CI_Age folder
for (ci_age in c(0.50, 0.25, 0.15, 0.10)) {
  for (section in names) {
    ages <- do_filtering(df=big_data,name=section,prop=prop_val,comp=hematite_grains,low_thrs = lo_thrs,up_thrs=hi_thrs, 
                         scale=scale,pts=pts_omit,age_prop=ci_age,mswd_cutoff=mswd,type=type)
    
    sec <- tolower(section)
    out_path <- file.path("data/geochron/plotting/single_grain", paste0(ci_age * 100, "_CI_Age"), paste0(sec, "_ages"))
    write.csv(ages$low_spread, file.path(out_path, paste0(sec, "_low_pass.csv")), row.names = FALSE)
    write.csv(ages$high_spread, file.path(out_path, paste0(sec, "_hi_pass.csv")), row.names = FALSE)
  }
}


##### Textural Processing #######

lr_if_low<-text_ages(lra_ages$low_spread,lr_text,'IF')
lr_if_hi<-text_ages(lra_ages$high_spread,lr_text,'IF')

lr_eh_low<-text_ages(lra_ages$low_spread,lr_text,'EH')
lr_eh_hi<-text_ages(lra_ages$high_spread,lr_text,'EH')

lr_mh_low<-text_ages(lra_ages$low_spread,lr_text,'MH')
lr_mh_hi<-text_ages(lra_ages$high_spread,lr_text,'MH')

lr_m_low<-text_ages(lra_ages$low_spread,lr_text,'M')
lr_m_hi<-text_ages(lra_ages$high_spread,lr_text,'M')

lr_fh_low<-text_ages(lra_ages$low_spread,lr_text,'FH')
lr_fh_hi<-text_ages(lra_ages$high_spread,lr_text,'FH')



write.csv(lr_if_low,"data/geochron/plotting/txt_ages/lra_text_ages/lra_if_low.csv",row.names = FALSE)
write.csv(lr_if_hi,"data/geochron/plotting/txt_ages/lra_text_ages/lra_if_hi.csv",row.names = FALSE)
write.csv(lr_eh_low,"data/geochron/plotting/txt_ages/lra_text_ages/lra_eh_low.csv",row.names = FALSE)
write.csv(lr_eh_hi,"data/geochron/plotting/txt_ages/lra_text_ages/lra_eh_hi.csv",row.names = FALSE)
write.csv(lr_mh_low,"data/geochron/plotting/txt_ages/lra_text_ages/lra_mh_low.csv",row.names = FALSE)
write.csv(lr_mh_hi,"data/geochron/plotting/txt_ages/lra_text_ages/lra_mh_hi.csv",row.names = FALSE)
write.csv(lr_m_low,"data/geochron/plotting/txt_ages/lra_text_ages/lra_m_low.csv",row.names = FALSE)
write.csv(lr_m_hi,"data/geochron/plotting/txt_ages/lra_text_ages/lra_m_hi.csv",row.names = FALSE)
write.csv(lr_fh_low,"data/geochron/plotting/txt_ages/lra_text_ages/lra_fh_low.csv",row.names = FALSE)
write.csv(lr_fh_hi,"data/geochron/plotting/txt_ages/lra_text_ages/lra_fh_hi.csv",row.names = FALSE)




# BRC


brc_if_low<-text_ages(brc_ages$low_spread,br_text,'IF')
brc_if_hi<-text_ages(brc_ages$high_spread,br_text,'IF')

brc_eh_low<-text_ages(brc_ages$low_spread,br_text,'EH')
brc_eh_hi<-text_ages(brc_ages$high_spread,br_text,'EH')

brc_mh_low<-text_ages(brc_ages$low_spread,br_text,'MH')
brc_mh_hi<-text_ages(brc_ages$high_spread,br_text,'MH')

brc_m_low<-text_ages(brc_ages$low_spread,br_text,'M')
brc_m_hi<-text_ages(brc_ages$high_spread,br_text,'M')

brc_fh_low<-text_ages(brc_ages$low_spread,br_text,'FH')
brc_fh_hi<-text_ages(brc_ages$high_spread,br_text,'FH')

write.csv(brc_if_low,"data/geochron/plotting/txt_ages/brc_text_ages/brc_if_low.csv",row.names = FALSE)
write.csv(brc_if_hi,"data/geochron/plotting/txt_ages/brc_text_ages/brc_if_hi.csv",row.names = FALSE)
write.csv(brc_eh_low,"data/geochron/plotting/txt_ages/brc_text_ages/brc_eh_low.csv",row.names = FALSE)
write.csv(brc_eh_hi,"data/geochron/plotting/txt_ages/brc_text_ages/brc_eh_hi.csv",row.names = FALSE)
write.csv(brc_mh_low,"data/geochron/plotting/txt_ages/brc_text_ages/brc_mh_low.csv",row.names = FALSE)
write.csv(brc_mh_hi,"data/geochron/plotting/txt_ages/brc_text_ages/brc_mh_hi.csv",row.names = FALSE)
write.csv(brc_m_low,"data/geochron/plotting/txt_ages/brc_text_ages/brc_m_low.csv",row.names = FALSE)
write.csv(brc_m_hi,"data/geochron/plotting/txt_ages/brc_text_ages/brc_m_hi.csv",row.names = FALSE)
write.csv(brc_fh_low,"data/geochron/plotting/txt_ages/brc_text_ages/brc_fh_low.csv",row.names = FALSE)
write.csv(brc_fh_hi,"data/geochron/plotting/txt_ages/brc_text_ages/brc_fh_hi.csv",row.names = FALSE)






#BRe 

bre_if_low<-text_ages(bre_ages$low_spread,bre_text,'IF')
bre_if_hi<-text_ages(bre_ages$high_spread,bre_text,'IF')

bre_eh_low<-text_ages(bre_ages$low_spread,bre_text,'EH')
bre_eh_hi<-text_ages(bre_ages$high_spread,bre_text,'EH')

bre_mh_low<-text_ages(bre_ages$low_spread,bre_text,'MH')
bre_mh_hi<-text_ages(bre_ages$high_spread,bre_text,'MH')

bre_m_low<-text_ages(bre_ages$low_spread,bre_text,'M')
bre_m_hi<-text_ages(bre_ages$high_spread,bre_text,'M')

bre_fh_low<-text_ages(bre_ages$low_spread,bre_text,'FH')
bre_fh_hi<-text_ages(bre_ages$high_spread,bre_text,'FH')


write.csv(bre_if_low,"data/geochron/plotting/txt_ages/bre_text_ages/bre_if_low.csv",row.names = FALSE)
write.csv(bre_if_hi,"data/geochron/plotting/txt_ages/bre_text_ages/bre_if_hi.csv",row.names = FALSE)
write.csv(bre_eh_low,"data/geochron/plotting/txt_ages/bre_text_ages/bre_eh_low.csv",row.names = FALSE)
write.csv(bre_eh_hi,"data/geochron/plotting/txt_ages/bre_text_ages/bre_eh_hi.csv",row.names = FALSE)
write.csv(bre_mh_low,"data/geochron/plotting/txt_ages/bre_text_ages/bre_mh_low.csv",row.names = FALSE)
write.csv(bre_mh_hi,"data/geochron/plotting/txt_ages/bre_text_ages/bre_mh_hi.csv",row.names = FALSE)
write.csv(bre_m_low,"data/geochron/plotting/txt_ages/bre_text_ages/bre_m_low.csv",row.names = FALSE)
write.csv(bre_m_hi,"data/geochron/plotting/txt_ages/bre_text_ages/bre_m_hi.csv",row.names = FALSE)
write.csv(bre_fh_low,"data/geochron/plotting/txt_ages/bre_text_ages/bre_fh_low.csv",row.names = FALSE)
write.csv(bre_fh_hi,"data/geochron/plotting/txt_ages/bre_text_ages/bre_fh_hi.csv",row.names = FALSE)




