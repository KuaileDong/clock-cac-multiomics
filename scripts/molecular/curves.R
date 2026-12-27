source('scripts/molecular/plotRNA.R')
path=fgsea::gmtPathways('data/annotations/Hallmark_2020.gmt')
pans=list()
for(n in names(ids)){
 a=fread(paste0(o,'RNA_',n,'.csv'))[order(-t)];h=fread(paste0(o,'pathway_comparison.csv'))[task==n]
 for(k in if(n=='Presence')c('Inflammatory Response','Interferon Gamma Response') else c('Oxidative Phosphorylation','Glycolysis')){
  hit=a$id%in%path[[k]];v=abs(a$t)*hit;u=data.table(rank=seq_len(nrow(a)),ES=cumsum(v/sum(v)-(!hit)/sum(!hit)),hit=hit)
  r=h[pathway==k];pans[[k]]=ggplot(u,aes(rank,ES))+geom_hline(yintercept=0,col=gray)+geom_line(linewidth=.65,color=pal[n])+geom_rug(data=u[hit==TRUE],sides='b',alpha=.25,color=pal[n])+labs(title=k,subtitle=sprintf('%s   /   NES %.2f    GSEA q %.2g    CAMERA q %.2g',n,r$NES,r$padj,r$cam),x='Gene rank',y='Running enrichment')+theme(plot.subtitle=element_text(size=8))
 }
}
export(wrap_plots(pans,ncol=2)+plot_annotation(tag_levels='A'),'F16_GSEA',8.5,6.3)
s=fread(paste0(o,'model_EWAS.csv'))
p=ggplot(s,aes(rankX,rankY))
s[,rankX:=frank(importance)/.N,by=task];s[,rankY:=frank(abs(t))/.N,by=task]
p=ggplot(s,aes(rankX,rankY,colour=task))+geom_point(alpha=.32,size=.75)+geom_smooth(method='lm',formula=y~x,se=FALSE,color=navy)+facet_wrap(~task)+scale_color_manual(values=pal,guide='none')+labs(title='Neural attribution and adjusted methylation associations',x='Mean absolute integrated gradient   /   percentile',y='Absolute moderated t   /   percentile')
export(p,'F17_model',8,4)
