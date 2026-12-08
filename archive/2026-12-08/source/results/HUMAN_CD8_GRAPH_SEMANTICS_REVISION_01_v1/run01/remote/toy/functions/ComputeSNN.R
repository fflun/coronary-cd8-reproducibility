function (nn_ranked, prune) 
{
    .Call("_Seurat_ComputeSNN", PACKAGE = "Seurat", nn_ranked, 
        prune)
}
<bytecode: 0x58d65186c580>
<environment: namespace:Seurat>
