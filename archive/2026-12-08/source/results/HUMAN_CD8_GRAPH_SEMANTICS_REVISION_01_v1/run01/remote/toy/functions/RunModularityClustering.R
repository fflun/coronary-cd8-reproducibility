function (SNN = matrix(), modularity = 1, resolution = 0.8, algorithm = 1, 
    n.start = 10, n.iter = 10, random.seed = 0, print.output = TRUE, 
    temp.file.location = NULL, edge.file.name = NULL) 
{
    edge_file <- edge.file.name %||% ""
    clusters <- RunModularityClusteringCpp(SNN, modularity, resolution, 
        algorithm, n.start, n.iter, random.seed, print.output, 
        edge_file)
    return(clusters)
}
<bytecode: 0x58d65187c200>
<environment: namespace:Seurat>
