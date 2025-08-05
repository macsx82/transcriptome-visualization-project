#custom function to get more PCA components following example from https://support.bioconductor.org/p/9141885/
plotPCA_multiple = function(object, intgroup="condition", ntop=10000, returnData=TRUE,nPC=10, colorVar="condition"){
    # object <- raw_current_dds.vsd
    # intgroup=c("shortLetterCode","ishak_fixed").
    # colorVar <- ishak_fixed
    #test pca with different normalizations with a CUSTOM plotPCA function
    source(paste0(base_r_scripts,'/DESeq2plotPCAcustom.R'))
    # pca_all <- plotPCA(raw_current_dds.vsd, intgroup="condition", returnData=TRUE,ntop=10000)
    pca_all <- plotPCAcustom(object, intgroup=intgroup, returnData=returnData,ntop=ntop,nPC=nPC)

    # want to add some labels
    # pca_all$replicate <- gsub("Lione\\.HepG2\\..+\\.","",pca_all$name)
    # pca_all$replicate <- gsub(".[a-z,A-Z,0-9]*\\..*([0-9]+)$","\\1",pca_all$name)
    #and plot 4 PC
    pc_comp <- list(c(1,2),c(1,3),c(2,3),c(3,4))
    for (pc_couple in pc_comp){
        print(pc_couple)
        pl <- ggplot(pca_all, aes(x=get(paste0("PC",pc_couple[1])),y=get(paste0("PC",pc_couple[2])), color=get(colorVar)))
        # pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
        pl <- pl + geom_point(size=4, aes(shape=shortLetterCode))
        # pl <- pl + geom_point(size=4)
        pl <- pl + scale_color_viridis(name="Fibrosis group" , discrete=TRUE)
        # pl <- pl + stat_ellipse(type="norm", linetype=2)
        pl <- pl + ylab(paste0("PC",pc_couple[2]," (", round(attr(pca_all,'percentVar')[pc_couple[2]]*100,2),"%)"))
        pl <- pl + xlab(paste0("PC",pc_couple[1]," (", round(attr(pca_all,'percentVar')[pc_couple[1]]*100,2),"%)"))
        pl <- pl + theme_bw()
        pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
        pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
        ggsave(filename=paste0(plot_prefix,"_PCA",paste(pc_couple,collapse=""),"_plot_standard.pdf"),plot=pl,width = 14, height = 4)
    }
}