# -*- coding: utf-8 -*-
"""
@File    : MORF9_Homolog_Expression.py
@Time    : 2026-10-29 15:47:15
@Author  : Ming CHEN
@E-mail : chenm@big.ac.cn
"""

import collections, os, statistics, sys

def Species_Dataset_Gene(Species_Dataset_ID_Gene_ID):
    '''
    Reading "MORF9_Homologs.txt".
    '''

    # The dictionary of {Species & Dataset} and Gene ID.
    species_dataset_gene_id = collections.defaultdict(list)

    for line in open(Species_Dataset_ID_Gene_ID, 'r', encoding = 'utf-16'):

        new_line = line.strip()
        cols = new_line.split('\t')

        if cols[0] == 'Species':
            continue

        else:
            species = cols[0]
            dataset_id = cols[1]
            gene_id = cols[3]

            species_dataset_gene_id[species + '~' + dataset_id].append(gene_id)

    return species_dataset_gene_id


def Species_Dataset_Sample(Species_Root_Experimental_Control):

    '''
    Reading "Species_Root_Experimental_Control.txt"
    '''

    # The dictionary of {species & dataset ID} and sample IDs.
    species_dataset_sample = collections.defaultdict(list)
    
    for line in open(Species_Root_Experimental_Control, 'r', encoding = 'utf-16'):

        new_line = line.strip()
        cols = new_line.split('\t')

        if cols[0] == 'Species':
            continue

        else:
            species = cols[0]
            dataset_id = cols[1]
            sample_ids = cols[2].split('; ')

            species_dataset_sample[species + '~' + dataset_id] = sample_ids

    return species_dataset_sample


def Seize_Expression_Across_Species(Expression_Matrices_Path, species_dataset_id_gene_id, Species_Root_Experimental_Control):
    '''
    Seize MORF9 expression across different species.
    '''

    # The dictionary of Species and MORF median expression value.
    species_factor_median_expression = collections.defaultdict(list)

    # The dictionary of {Species & Dataset} and Gene ID.
    species_dataset_gene_id = Species_Dataset_Gene(species_dataset_id_gene_id)

    # The dictionary of {species & dataset ID} and sample IDs.
    species_dataset_sample = Species_Dataset_Sample(Species_Root_Experimental_Control)

    for file_name in os.listdir(Expression_Matrices_Path):

        dataset_id = file_name.split('_')[0]

        for species_dataset_id in species_dataset_sample.keys():

            Species = species_dataset_id.split('~')[0]
            Dataset_ID = species_dataset_id.split('~')[-1]

            if dataset_id == Dataset_ID:

                # The list of indexes of sample IDs in gene expression matrices.
                sample_index = []

                # Reading the gene expression matrix.
                for line in open(os.path.join(Expression_Matrices_Path, file_name), 'r'):

                    new_line = line.strip()
                    cols = new_line.split('\t')

                    if cols[0] == 'ID':
                        sample_index = [cols.index(i) for i in species_dataset_sample[species_dataset_id]]

                    else:
                        
                        for gene_id in species_dataset_gene_id[Species + '~' + Dataset_ID]:

                            if gene_id in cols[0]:

                                # The list of target gene expression values.
                                target_expression_value = [float(cols[i]) for i in sample_index]

                                # The median value gene expression.
                                median_gene_expression = statistics.median(target_expression_value)

                                species_factor_median_expression[Species + '~' + dataset_id].append(gene_id + '~' + str(median_gene_expression))

    return species_factor_median_expression


def main():

    # The dictionary of {species & editing factor family} and median gene expression values.
    species_factor_median_expression = Seize_Expression_Across_Species(sys.argv[1], sys.argv[2], sys.argv[3])

    # The output file of species & editing factor and editing factor expression.
    species_expression = open(sys.argv[4], 'w')
    species_expression.write("Species\tDataset_ID\tGene_ID\tMORF9_Median_Expression\n")

    for species_dataset, gene_id_median_expressions in species_factor_median_expression.items():

        species = species_dataset.split('~')[0]
        dataset_id = species_dataset.split('~')[1]

        for gene_id_median_expression in gene_id_median_expressions:

            gene_id = gene_id_median_expression.split('~')[0]
            median_expression = gene_id_median_expression.split('~')[1]

            species_expression.write(species + '\t' + dataset_id + '\t' + gene_id + '\t' + median_expression + '\n')

    species_expression.close()


if __name__ == '__main__':
    main()