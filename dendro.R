library(Seurat)
library(dendextend)
library(ggplot2)
library(viridis)
library(circlize)
library(fields)
library(shiny)
library(shinydashboard)
library(ggplot2)


base_dir <- "/g/arendt/Phil/Platynereis_dumerilii/00_seurat_data_objects"
path <- paste(base_dir, "/Current_best_object/6dpf/", sep="")
object <- list.files(path = path)
path_to_object <- paste(path, object, sep = "")

sc_data <- readRDS(file = path_to_object)


# # Function to plot color bar
# color.bar <- function(lut, min, max=-min, nticks=11, ticks=seq(0, 10, len=nticks), title='') {
#   scale = (length(lut)-1)/(max-min)
#   
#   # dev.new(width=1.75, height=5)
#   points(c(0,10), c(0, 10))
#   axis(2, ticks, las=1)
#   for (i in 1:(length(lut)-1)) {
#     y = (i-1)/scale + min
#     rect(0,y,10,y+1/scale, col=lut[i], border=NA)
#   }
# }

# get cluster averages
# cluster.averages <- AverageExpression(sc_data, assays = "RNA")
cluster.averages <- read.csv("/g/arendt/npapadop/data/ensomatosis/cluster_average.csv")

# translate expression values to colors:
values <- as.numeric(cluster.averages[["RNA"]][80394,])
ii <- cut(values, breaks = seq(min(values), max(values), len = 100), 
          include.lowest = TRUE)
## Use bin indices, ii, to select color from vector of n-1 equally spaced colors
colors <- viridis(99)[ii]


# calculate dendrogram of cluster averages
dd_cor <- cor(cluster.averages[["RNA"]])

# calculate clustering
hc <- hclust(as.dist(1-dd_cor), method = "ward.D2")

# # create dendrogram
# dend <- hc %>% as.dendrogram %>%
#   set("by_labels_branches_col", value=which(values>45), type = "any") %>%
#   set("branches_lwd", 3) %>%
#   set("leaves_pch", 19) %>%
#   set("leaves_cex", 1.7) %>%
#   set("leaves_col", colors[hc$order]) %>%
#   raise.dendrogram (0.1)
# 
# plot(dend)
# 
# grp <- c(rep(1, times=100), rep(2, times=90))
# 
# N <- length(hc$labels)
# # circlize_dendrogram(dend, labels_track_height = NA)
# # In the following we get the dendrogram but can also get extra information on top of it
# circos.initialize("foo", xlim = c(0, N))
# # extra info:
# circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
#   circos.rect(1:N-0.8, rep(0, N), 1:N-0.2, 0.1, col = grp[hc$order], border = NA)
# }, bg.border = NA)
# # dendrogram labels
# circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
#   circos.text(1:N-0.75, rep(0, N), labels(dend), col = labels_colors(dend),
#               facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
# }, bg.border = NA, track.height = 0.1)
# max_height = attr(dend, "height")
# # actual dendrogram
# circos.track(ylim = c(0, max_height), panel.fun = function(x, y) {
#   circos.dendrogram(dend, max_height = max_height)
# }, track.height = 0.5, bg.border = NA)
# 
# gene_name <- rownames(sc_data@assays$RNA@data)[80394]
# text(0, 0, gene_name, cex=2)
# 
# legend(0.6, 2, title = "annotation", legend = paste("catg.", unique(grp)), fill = unique(grp))
# image.plot(legend.only=T, zlim=range(values), col=viridis(100), legend.shrink = 0.4)
# 

ui <- dashboardPage(
  dashboardHeader(),
  dashboardSidebar(sliderInput("slider", "Expression Cutoff", min=0, max=as.integer(max(values)), step=1, value=25)),
  dashboardBody(
    fillPage(
      # tags$style(type = "text/css", "#plot1 {height: calc(100vh - 80px) !important;}"),
      
      plotOutput('plot1', width = "100%"),
      plotOutput('plot2', width = "50%")
    )))

server <- function(input, output, session) { 
  output$plot1 <- renderPlot({
    dend <- hc %>% as.dendrogram %>%
      set("by_labels_branches_col", value=which(values>input$slider), type = "any") %>%
      set("branches_lwd", 3) %>%
      set("leaves_pch", 19) %>%
      set("leaves_cex", 1.7) %>%
      set("leaves_col", colors[hc$order]) %>%
      raise.dendrogram (0.1)
    
    circos.initialize("foo", xlim = c(0, N))
    # extra info:
    circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
      circos.rect(1:N-0.8, rep(0, N), 1:N-0.2, 0.1, col = grp[hc$order], border = NA)
    }, bg.border = NA)
    # dendrogram labels
    circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
      circos.text(1:N-0.75, rep(0, N), labels(dend), col = labels_colors(dend),
                  facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
    }, bg.border = NA, track.height = 0.1)
    max_height = attr(dend, "height")
    # actual dendrogram
    circos.track(ylim = c(0, max_height), panel.fun = function(x, y) {
      circos.dendrogram(dend, max_height = max_height)
    }, track.height = 0.5, bg.border = NA)
    
    gene_name <- rownames(sc_data@assays$RNA@data)[80394]
    text(0, 0, gene_name, cex=2)
    
    legend(0.6, 2, title = "annotation", legend = paste("catg.", unique(grp)), fill = unique(grp))
    image.plot(legend.only=T, zlim=range(values), col=viridis(100), legend.shrink = 0.4)
  })
  
  output$plot2 <- renderPlot({
    hist(values, breaks=100)
    abline(v=input$slider, col="red", lwd=3)
  })
}

shinyApp(ui, server)
