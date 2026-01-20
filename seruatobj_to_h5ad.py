import scanpy as sc
import anndata
import pandas as pd
import argparse


def convert_seurat_to_h5ad(seurat_obj, output_file):
    """
    Convert a Seurat V5 object with multiple samples to h5ad format
    
    Args:
        seurat_obj: Seurat V5 object
        output_file: Path to save the h5ad file
    """
    # Convert Seurat to AnnData
    adata = sc.read_h5ad(seurat_obj)
    
    # Ensure sample information is preserved
    if 'orig.ident' in adata.obs.columns:
        adata.obs['sample'] = adata.obs['orig.ident']
    
    # Write to h5ad file
    adata.write_h5ad(output_file)
    print(f"Successfully converted Seurat object to h5ad: {output_file}")


def main():
    parser = argparse.ArgumentParser(description='Convert Seurat V5 object to h5ad format')
    parser.add_argument('--input', '-i', required=True,
                      help='Input Seurat object (.h5ad file)')
    parser.add_argument('--output', '-o', required=True,
                      help='Output h5ad file path')
    
    args = parser.parse_args()
    
    try:
        # Load Seurat object
        seurat_obj = args.input
        convert_seurat_to_h5ad(seurat_obj, args.output)
    except Exception as e:
        print(f"Error: {str(e)}")
        exit(1)


if __name__ == "__main__":
    main()




# Example usage:
directory_path = "results/008.merged.loom.out/"   # Replace with the actual path
merged_looms = list_files_in_directory(directory_path)


pattern= re.compile(r'.+/(.+?).merged.loom')
samplename = [pattern.sub(r"\1", p) for p in merged_looms]


seurat_h5ad = "results/003.Seurat5.out/003.sc.combined.Seuratobj.h5ad"


adata_from_seurat = sc.read_h5ad(seurat_h5ad)
adata_from_seurat.obs.index = adata_from_seurat.obs.index.str.replace('-1', 'x').str.replace(r'_', ':')
adata_from_seurat.var_names = adata_from_seurat.var_names.str.replace("-", "_")


for merged_loom in merged_looms:
    adata = sc.read_loom(merged_loom)
    adata.var_names_make_unique()
    # Remove observations/features not present in data from Seurat
    adata = adata[
        adata_from_seurat.obs_names.intersection(adata.obs_names),
        adata_from_seurat.var_names.intersection(adata.var_names)
    ]


    adata_from_seurat = adata_from_seurat[
        adata_from_seurat.obs_names.intersection(adata.obs_names),
        adata_from_seurat.var_names.intersection(adata.var_names)
    ]


    assert np.all(adata_from_seurat.obs_names == adata.obs_names), "obs_names are in different order"
    # Add Seurat UMAP embedding and clusters
    adata.obs['seurat_clusters'] = adata_from_seurat.obs['seurat_clusters']
    adata.obsm['X_umap'] = adata_from_seurat.obsm['X_umap']




    ## scVelo Dynamic model
    scv.pl.proportions(adata,save = "Braf.Us.S.pdf")
    scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=2000)
    scv.pp.moments(adata, n_pcs=30, n_neighbors=30) # cell amount will influence the setting of n_neighbors


    scv.tl.recover_dynamics(adata, n_jobs=110)
    scv.tl.velocity(adata, mode='dynamical')


    scv.tl.velocity_graph(adata, n_jobs = 110)
    scv.pl.velocity_embedding_stream(adata, 
                                    basis= 'umap',
                                    color="seurat_clusters",
                                    legend_fontsize=9,
                                    save = "results/003.Seurat5.out/Braf.scVelo.embedding.stream.svg")


    scv.tl.recover_latent_time(adata, root_key = 'root_key' )
    scv.pl.scatter(adata, color='latent_time', color_map='gnuplot', size=20, dpi=100, 
                   save = "results/003.Seurat5.out/Braf.latent.time.svg")
