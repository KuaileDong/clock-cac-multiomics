# Times New Roman、黑色标注、600 dpi；按结果表重新绘图。
root=getwd()
setwd(root)
exportdir='figures/molecular/'
base_source=base::source
source=function(file,...){
 code=readLines(file,warn=FALSE)
 code=gsub("aes(label=gene),seed=7,size=3","aes(label=gene),colour='black',seed=7,size=3.6",code,fixed=TRUE)
 code=gsub("size=2.6,max.overlaps","size=3.4,max.overlaps",code,fixed=TRUE)
 code=gsub("size=3)+scale_fill_gradient2","size=3.6)+scale_fill_gradient2",code,fixed=TRUE)
 code=code[!grepl("^capture.output",code)]
 code=gsub("if(sys.nframe()==0)","if(TRUE)",code,fixed=TRUE)
 code=gsub("results/molecular/R_environment.txt","/tmp/codex_R_environment13.txt",code,fixed=TRUE)
 if(grepl('plotRNA.R$',file)){
  code=gsub("facet_wrap(~task,scales='free_y')","facet_wrap(~task,scales='free_y',ncol=1)",code,fixed=TRUE)
  code=gsub("'F08_GO',10,6.4","'F08_GO',10,9.5",code,fixed=TRUE)
  code=gsub("export((a+b)+plot_annotation(tag_levels='A'),'F07","export((a+(b+guides(colour='none')))+plot_annotation(tag_levels='A'),'F07",code,fixed=TRUE)
  code=append(code,"update_geom_defaults('text',list(family='Times New Roman',colour='black'));update_geom_defaults('text_repel',list(family='Times New Roman',colour='black'))",after=1)
  k=which(grepl('^export=function',code));end=which(grepl('^both=function',code))
  code=c(code[1:(k-1)],'export=function(p,n,w=8,h=4.5){',
  'p=p+plot_layout(guides="collect");p=p & theme(legend.box="vertical",legend.box.spacing=unit(3,"pt"),text=element_text(family="Times New Roman",colour="black",size=14*w/8),axis.text=element_text(colour="black",size=12*w/8),axis.title=element_text(colour="black",size=13*w/8),legend.text=element_text(colour="black",size=12*w/8),legend.title=element_text(colour="black",size=12*w/8),plot.title=element_text(colour="black",size=14*w/8),strip.text=element_text(colour="black",size=12*w/8),plot.tag=element_text(colour="black"),panel.grid=element_blank(),panel.grid.major=element_blank(),panel.grid.minor=element_blank(),axis.line=element_line(colour="black",linewidth=.3),axis.ticks=element_line(colour="black"))',
  'for(ext in c("png","svg","pdf"))ggsave(paste0(exportdir,n,".",ext),plot=p,width=w,height=h,dpi=600,device=switch(ext,png=ragg::agg_png,svg=svglite::svglite,pdf=cairo_pdf),bg="white")',
  '}',code[end:length(code)])
 }
 if(grepl("common.R$",file))code=c(code,"write=function(x,n)invisible(NULL)")
 eval(parse(text=code),envir=.GlobalEnv)
}
source('scripts/molecular/integrate.R')
source('scripts/molecular/curves.R')
