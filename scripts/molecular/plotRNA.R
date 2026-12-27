source('scripts/molecular/common.R');library(ggplot2);library(patchwork);library(ggrepel)
navy='#173552';teal='#007F82';red='#CA512F';gray='#A6B8C4';pal=c(Burden=red,Presence=teal)
theme_set(theme_minimal(base_size=10)+theme(text=element_text(colour=navy),panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#EBEFF2',linewidth=.3),plot.title=element_text(face='bold',size=11),plot.tag=element_text(face='bold'),axis.text=element_text(colour=navy),legend.position='bottom',plot.margin=margin(8,9,8,9),strip.text=element_text(face='bold'),plot.background=element_rect(fill='white',color=NA)))
export=function(p,n,w=8,h=4.5){
 for(ext in c('pdf','svg','png'))ggsave(paste0(fig,n,'.',ext),plot=p,width=w,height=h,dpi=600,device=switch(ext,pdf=cairo_pdf,svg=svglite::svglite,png=ragg::agg_png),bg='white')
}
both=function(n)rbindlist(lapply(names(ids),function(k)fread(paste0(o,n,'_',k,'.csv'))[,task:=k]))
vol=function(x,n){
 pp=lapply(names(ids),function(k){
 a=x[task==k];l=a[order(p)][1:5]
 ggplot(a,aes(beta,-log10(p)))+geom_point(size=.55,alpha=.28,color=gray)+geom_point(data=l,color=pal[k],size=1.5)+geom_text_repel(data=l,aes(label=id),size=2.6,max.overlaps=Inf,seed=2,min.segment.length=0)+scale_y_continuous(expand=expansion(mult=c(.02,.25)))+labs(title=paste(k,'  /  ',sum(a$FDR<.05),' at FDR < 0.05'),x='Adjusted coefficient',y='−log10 P')
 })
 export(wrap_plots(pp)+plot_annotation(tag_levels='A'),n)
}
if(sys.nframe()==0){
vol(both('RNA'),'F06_RNA')
g=both('GSEA');h=both('CAMERA')
g=merge(g,h[,.(task,pathway,cam=FDR)],by=c('task','pathway'));write(g,'pathway_comparison')
sel=unique(g[order(padj),head(pathway,10),by=task]$V1)
u=g[pathway%in%sel];u[,name:=factor(pathway,levels=rev(sel))]
a=ggplot(u,aes(NES,name,col=task,shape=padj<.05))+geom_vline(xintercept=0,color=gray)+geom_point(size=2.7)+scale_color_manual(values=pal)+scale_shape_manual(values=c(1,16))+labs(x='Normalized enrichment score',y=NULL,title='Hallmark enrichment',shape='GSEA q < .05',col=NULL)
b=ggplot(u,aes(-log10(padj),-log10(cam),col=task))+geom_hline(yintercept=-log10(.05),linetype=2)+geom_vline(xintercept=-log10(.05),linetype=2)+geom_point(size=2)+scale_color_manual(values=pal)+labs(title='Correlation-aware check',x='GSEA  −log10 q',y='CAMERA  −log10 q',col=NULL)
export((a+b)+plot_annotation(tag_levels='A'),'F07_Hallmark',9,5.7)
go=both('GO');u=go[order(pval)][!duplicated(term),head(.SD,10),by=task]
u[,label:=stringr::str_wrap(term,38)]
export(ggplot(u,aes(NES,reorder(label,NES),size=size,colour=-log10(padj)))+geom_point()+facet_wrap(~task,scales='free_y')+scale_color_gradient(low=gray,high=red)+labs(title='Gene Ontology   /   Biological processes',y=NULL,x='Normalized enrichment score',size='Genes',colour='−log10 q'),'F08_GO',10,6.4)
v=fread(paste0(o,'module_traits.csv'));s=fread(paste0(o,'softpower.csv'));net=readRDS(paste0(o,'net.rds'))
a=ggplot(s,aes(Power,SFT.R.sq))+geom_line(color=navy)+geom_point(color=teal,size=2)+geom_vline(xintercept=net$power,linetype=2,color=red)+labs(title='Signed network fit',x='Soft power',y='Scale-free fit R²')
b=ggplot(v,aes(task,sub('ME','',module),fill=r))+geom_tile(colour='white')+geom_text(aes(label=sprintf('%.3f',r)),size=3)+scale_fill_gradient2(low='#8FC8E8',high='#F8AD8B',mid='white')+labs(title='Module associations',x=NULL,y=NULL,fill='Partial r')
export((a+b)+plot_annotation(tag_levels='A'),'F09_network',7.5,4.5)
ig=fread(paste0(o,'IG.csv'))
pan=lapply(c('M','RNA'),function(k){
 u=copy(ig[type==k]);u[,prob:=100*prob/sum(prob)];u[,severity:=100*severity/sum(severity)]
 u=u[order(-pmax(prob,severity))][1:12];u[,f:=reorder(feature,pmax(prob,severity))]
 ggplot(u,aes(y=f))+geom_segment(aes(x=prob,xend=severity,yend=f),color=gray)+geom_point(aes(x=prob,color='Presence'),size=2.4)+geom_point(aes(x=severity,color='Burden'),size=2.4)+scale_color_manual(values=pal)+labs(title=if(k=='M')'Clock CpGs' else 'RNA gene sets',x='Within-modality attribution (%)',y=NULL,color=NULL)
})
export(wrap_plots(pan,widths=c(1,1.3),guides='collect')+plot_annotation(tag_levels='A') & theme(legend.position='bottom'),'F10_IG',10,4.8)
}
