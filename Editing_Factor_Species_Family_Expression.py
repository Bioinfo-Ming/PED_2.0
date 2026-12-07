# -*- coding: utf-8 -*-
"""
@File    : Editing_Factor_Species_Family_Expression.py
@Time    : 2026-10-30 20:31:03
@Author  : Ming CHEN
@E-mail : chenm@big.ac.cn
"""

import collections, os, statistics, sys

def HallmarkDomainProteinGene(Hallmark_Domain_Gene_Protein_Path):
    '''
    Build the dictionary of IDs of editing factor hallmark domain-containing proteins and genes.
    '''

    # The dictionary of {species & gene ID} and protein ID.
    species_gene_prot_id = collections.defaultdict(str)

    # The path of PPR, MORF, ORRM, or OZ hallmark domain-containing proteins and genes.
    for species_prot_gene in os.listdir(Hallmark_Domain_Gene_Protein_Path):

        species = species_prot_gene.split('.')[0]

        # Reading each file.
        for line in open(os.path.join(Hallmark_Domain_Gene_Protein_Path, species_prot_gene), 'r'):

            new_line = line.strip()
            cols = new_line.split('\t')

            if species + '~' + cols[0] not in species_gene_prot_id.keys():

                species_gene_prot_id[species + '~' + cols[1]] = cols[0]

    return species_gene_prot_id


def SpeciesEditingFactorCandidate(Editing_Factor_Candidate_File):
    '''
    Build the dictionary of species and editing factor candidate list.
    '''

    # The the dictionary of species and editing factor candidates.
    species_editing_factor_candidate = collections.defaultdict(list)

    for line in open(Editing_Factor_Candidate_File, 'r'):

        new_line = line.strip()
        cols = new_line.split('\t')

        if cols[0] == 'Species' or cols[0] == '':
            continue

        else:

            species_editing_factor_candidate[cols[0]].append(cols[1])

    return species_editing_factor_candidate


def Species_Dataset_Sample(Species_Root_Experimental_Control):

    '''
    Reading "Species_Root_Experimental_Control.txt"
    '''

    # The dictionary of {species & dataset ID} and sample IDs.
    species_dataset_sample = collections.defaultdict(list)
    
    for line in open(Species_Root_Experimental_Control, 'r', encoding='utf-16'):

        new_line = line.strip()
        cols = new_line.split('\t')

        if cols[0] == 'Species' or cols[0] == '':
            continue

        else:
            species = cols[0]
            dataset_id = cols[1]
            sample_ids = cols[2].split('; ')

            species_dataset_sample[species + '~' + dataset_id] = sample_ids

    return species_dataset_sample


def Integrate_Hallmark_Gene_Expression(Expression_Matrices_Path, Species_Root_Experimental_Control):
    '''
    Integrate PPR, MORF, ORRM, or OZ expression across different species.
    '''

    # The dictionary of {species & gene ID} and median gene expression values.
    species_gene_median_expression = collections.defaultdict(str)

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

                        # Hallmark domian-containing gene ID.
                        gene_id = cols[0].strip('"').split('_')[0]

                        # The list of target gene expression values.
                        target_expression_value = [float(cols[i]) for i in sample_index]

                        # The median value gene expression.
                        median_gene_expression = statistics.median(target_expression_value)

                        species_gene_median_expression[Species + '~' + gene_id] = str(median_gene_expression)

    return species_gene_median_expression


def main():

    # The dictionary of {species & hallmark domain-containing gene ID} and median gene expression values.
    species_gene_median_expression = Integrate_Hallmark_Gene_Expression(sys.argv[1], sys.argv[2])

    # The output file of species & editing factor and editing factor expression.
    species_expression = open(sys.argv[3], 'w')
    species_expression.write("Species\tGene_ID\tGene_Median_Expression\n")

    # The dictionary of {species & hallmark domain-containing gene ID} and protein ID.
    species_gene_protein_id = HallmarkDomainProteinGene(sys.argv[4])

    # The dictionary of species and editing factor candidates
    species_factor_candidate = SpeciesEditingFactorCandidate(sys.argv[5])


    for species_gene, gene_median_expression in species_gene_median_expression.items():

        species = species_gene.split('~')[0]
        gene_id = species_gene.split('~')[1]

        if species_gene_protein_id[species + '~' + gene_id] in species_factor_candidate[species]:

            species_expression.write(species + '\t' + gene_id + '\t' + gene_median_expression + '\n')

    species_expression.close()


if __name__ == '__main__':
    main()