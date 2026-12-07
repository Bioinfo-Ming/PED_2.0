# -*- coding: utf-8 -*-
"""
@File    : Editing_Factor_Traits.py
@Time    : 2026-08-28 14:36:38
@Author  : Ming CHEN
@E-mail : chenm@big.ac.cn
"""

# Put libraries here.
import sys, collections

# The dictionary of plant trait ontologies and their subtypes.
trait_onto_subtype = collections.defaultdict(list)

# Reading the file containing plant trait ontologies and their subtypes.
for line in open(sys.argv[1], 'r', encoding = "utf-8"):

    new_line = line.strip()
    cols = new_line.split("\t")

    trait_ontology = cols[1]
    trait_ontology_subtype = cols[0]

    if trait_ontology_subtype not in trait_onto_subtype[trait_ontology]:

        trait_onto_subtype[trait_ontology].append(trait_ontology_subtype)

# The dictionary of {species & gene_id & editing_factor} and traits
species_id_factor_trait = collections.defaultdict(list)

# Reading the editing factor and trait file
for line in open(sys.argv[2], 'r', encoding = "utf-8"):

    new_line = line.strip()
    cols = new_line.split("\t")

    species = cols[0]
    gene_id = cols[1]
    editing_factor = cols[2]
    traits = cols[3]

    if ";" in traits:
    
        trait_list = traits.split("; ")

        for each_trait in trait_list:

            if each_trait not in species_id_factor_trait[species + "~" + gene_id + "~" + editing_factor]:

                species_id_factor_trait[species + "~" + gene_id + "~" + editing_factor].append(each_trait)

    elif traits not in species_id_factor_trait[species + "~" + gene_id + "~" + editing_factor]:

        species_id_factor_trait[species + "~" + gene_id + "~" + editing_factor].append(traits)

    else:

        continue

# Output the editing factor and trait file with merged traits
editing_factor_trait_merge = open(sys.argv[3], 'w', encoding = "utf-8")

for species_id_factor, trait_list in species_id_factor_trait.items():

    species = species_id_factor.split("~")[0]
    gene_id = species_id_factor.split("~")[1]
    editing_factor = species_id_factor.split("~")[2]

    if len(trait_list) > 1 and "Unknown" in trait_list:

        new_trait_list = [single_trait for single_trait in trait_list if single_trait != "Unknown"]
        editing_factor_trait_merge.write(species + "\t" + gene_id + "\t" + editing_factor + "\t" + "; ".join(new_trait_list) + "\n")

    else:

        editing_factor_trait_merge.write(species + "\t" + gene_id + "\t" + editing_factor + "\t" + "; ".join(trait_list) + "\n")

editing_factor_trait_merge.close()
        

# The dictionary of traits and {species & gene_id & editing_factor}
trait_species_id_factor = collections.defaultdict(list)

# Reading the editing factor and trait file with merged traits
for line in open(sys.argv[4], 'r', encoding = "utf-8"):

    new_line = line.strip()
    cols = new_line.split("\t")

    species = cols[0]
    gene_id = cols[1]
    editing_factor = cols[2]
    traits = cols[3]

    if ";" in traits:

        trait_list = traits.split("; ")

        for each_trait in trait_list:

            if species + "~" + gene_id + "~" + editing_factor not in trait_species_id_factor[each_trait]:
                trait_species_id_factor[each_trait].append(species + "~" + gene_id + "~" + editing_factor)

    elif species + "~" + gene_id + "~" + editing_factor not in trait_species_id_factor[traits]:
        trait_species_id_factor[traits].append(species + "~" + gene_id + "~" + editing_factor)


    else:

        continue


# The dictionary of plant trait ontologies and related editing factor.
trait_onto_factor = collections.defaultdict(list)

for trait, trait_subtype_list in trait_onto_subtype.items():

    for each_trait_subtype in trait_subtype_list:

        trait_onto_factor[trait].extend(trait_species_id_factor[each_trait_subtype])

# The statistics of the factor counts for each related plant trait. 
trait_factor_counts = open(sys.argv[5], 'w', encoding = "utf-8")
trait_factor_counts.write("Trait_Ontology" + "\t" + "Editing_Factor_Counts" + "\n")

for trait, factor in trait_onto_factor.items():

    factor_count = len(list(set(factor)))

    trait_factor_counts.write(trait + "\t" + str(factor_count) + "\n")

trait_factor_counts.close()