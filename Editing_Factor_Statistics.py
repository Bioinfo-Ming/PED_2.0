"""
@File    : Editing_Factor_Statistics.py
@Time    : 2026-08-24 16:47:03
@Author  : Ming CHEN
@E-mail  : chenm@big.ac.cn
"""

import sys, collections

# The dictionary of {species name & protein family} and the list of editing factor IDs.
species_protein_family_factor_ids = collections.defaultdict(list)

# The dictionary of {species name & protein family} and the list of editing factor names.
species_protein_family_factor_names = collections.defaultdict(list)

# The dictionary of {species name & protein family} and the number of editing events.
species_protein_family_event_counts = collections.defaultdict(int)

# Reading the editing factor statistic file.
for line in open(sys.argv[1], 'r', encoding =   "utf-8"):

    new_line = line.strip()
    cols = new_line.split('\t')

    species_name = cols[0]
    editing_factor_id = cols[1]
    editing_factor_name = cols[2]
    protein_family = cols[3]

    # The dictionary of {species name & protein family} and the number of editing events.
    species_protein_family_event_counts[species_name + "~" + protein_family] += 1

    if editing_factor_name not in species_protein_family_factor_names[species_name + "~" + protein_family]:

        if editing_factor_id == "NA":

            species_protein_family_factor_names[species_name + "~" + protein_family].append(editing_factor_name)

        elif editing_factor_id not in species_protein_family_factor_ids[species_name + "~" + protein_family]:

            species_protein_family_factor_names[species_name + "~" + protein_family].append(editing_factor_name)
            species_protein_family_factor_ids[species_name + "~" + protein_family].append(editing_factor_id)

        else:

            continue

# The output of editing factor statistics.
factor_output = open(sys.argv[2], 'w')
factor_output.write("Species\tProtein_Family\tEditing_Factor_Counts\tEditing_Event_Counts\n")

for species_name_protein_family, factor_list in species_protein_family_factor_names.items():

    factor_counts = str(len(factor_list))

    editing_event_counts =str(species_protein_family_event_counts[species_name_protein_family])

    species_name = species_name_protein_family.split('~')[0]
    protein_family = species_name_protein_family.split('~')[1]

    factor_output.write(species_name + "\t" + protein_family + "\t" + factor_counts + "\t" + editing_event_counts + "\n")

factor_output.close()