
enrich_prot2 <- function (de, universe, org, type.enrich = "go"){
  
  org <- switch(org, 
                human = org.Hs.eg.db::org.Hs.eg.db, 
                mouse = org.Mm.eg.db::org.Mm.eg.db)
  
  if (type.enrich == "go") {
    
    go.cc <- clusterProfiler::enrichGO(gene = de, 
                                       OrgDb = org, 
                                       universe = universe, 
                                       keyType = "SYMBOL", 
                                       ont = "CC", 
                                       pAdjustMethod = "BH", 
                                       pvalueCutoff = 0.01, 
                                       qvalueCutoff = 0.05, 
                                       readable = TRUE)
    
    go.bp <- clusterProfiler::enrichGO(gene = de, 
                                       OrgDb = org, 
                                       universe = universe, 
                                       keyType = "SYMBOL", 
                                       ont = "BP", 
                                       pAdjustMethod = "BH", 
                                       pvalueCutoff = 0.01, 
                                       qvalueCutoff = 0.05, 
                                       readable = TRUE)
    
    go.mf <- clusterProfiler::enrichGO(gene = de, 
                                       OrgDb = org, 
                                       universe = universe, 
                                       keyType = "SYMBOL", 
                                       ont = "MF", 
                                       pAdjustMethod = "BH", 
                                       pvalueCutoff = 0.01, 
                                       qvalueCutoff = 0.05, 
                                       readable = TRUE)
    
    go.list <- list(go.cc = go.cc, go.bp = go.bp, go.mf = go.mf)
    return(go.list)
  }
  else {
    gsea.cc <- clusterProfiler::gseGO(geneList = de, OrgDb = org, 
                                      ont = "CC", minGSSize = 100, 
                                      maxGSSize = 500, pvalueCutoff = 0.05, 
                                      verbose = FALSE)
    gsea.bp <- clusterProfiler::gseGO(geneList = de, OrgDb = org, 
                                      ont = "BP", minGSSize = 100, 
                                      maxGSSize = 500, pvalueCutoff = 0.05, 
                                      verbose = FALSE)
    gsea.mf <- clusterProfiler::gseGO(geneList = de, OrgDb = org, 
                                      ont = "MF", minGSSize = 100, 
                                      maxGSSize = 500, pvalueCutoff = 0.05, 
                                      verbose = FALSE)
    
    gsea.list <- list(gsea.cc = clusterProfiler::setReadable(gsea.cc, org), 
                      gsea.bp = clusterProfiler::setReadable(gsea.bp,org), 
                      gsea.mf = clusterProfiler::setReadable(gsea.mf, org))
    return(gsea.list)
  }
}
