library(minfi)
library(dplyr)
library(stringr)
library(ggplot2)
library(tidyr)
library(ggbeeswarm)

plot_MDS = function(grset, targets, dims, color = NULL, shape = NULL, size = NULL,
                    top = 50000){

  MDS = limma::plotMDS(minfi::getM(grset), gene.selection = "common", top = top, 
                dim = dims, plot = FALSE)
  
  x_lab = paste("PC",dims[1], " (", 
                100*signif(MDS$var.explained[dims[1]], 4), "%)", sep = "")
  y_lab = paste("PC",dims[2], " (", 
                100*signif(MDS$var.explained[dims[2]], 4), "%)", sep = "")
  
  tmp = data.frame(x = MDS$x, y = MDS$y, 
             ID = targets$ID) %>%
    left_join(targets) 
  if (is.null(color) & is.null(shape) & is.null(size)){
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 color = !!color, shape = !!shape))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)
  }else if(is.null(color) & is.null(size)){
    shape = sym(shape)
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 shape = !!shape))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)
  }else if(is.null(shape) & is.null(size)){
    color = sym(color)
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 color = !!color))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)
  }else if(is.null(shape) & is.null(color)){
    size = sym(size)
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 size = !!size))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)
  }else if(is.null(color)){
    size = sym(size)
    shape = sym(shape)
    
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 size = !!size, shape = !!shape))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)
  }else if(is.null(shape)){
    size = sym(size)
    color = sym(color)
    
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 size = !!size, color = !!color))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)
  }else if(is.null(size)){
    color = sym(color)
    shape = sym(shape)
    
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 color = !!color, shape = !!shape))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)   
  }else{
    color = sym(color)
    shape = sym(shape)
    size = sym(size)
    tmp %>%
      ggplot(aes(x = x, y = y, label = ID, 
                 treatment = Sample_Group,
                 size = !!size,
                 color = !!color, shape = !!shape))+
      geom_point()+
      labs(x = x_lab,
           y = y_lab)     
  }

}


plot_cpgs = function(beta_vals, cpgs, targets, x = "Sample_Group"){
  x = sym(x)
  beta_vals[rownames(beta_vals) %in% cpgs, ] %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cpg") %>%
    pivot_longer(-cpg, names_to = "ID", values_to = "beta") %>%
    left_join(targets) %>%
    ggplot(aes(x = !!x, y = beta))+
    geom_point()+
    facet_wrap(~cpg, scales = "free_y")
  
}
