# -*- encoding: utf-8 -*-
'''
@File    :   EFDetector.py
@Time    :   2026/07/28 22:18
@Author  :   Ming Chen
@Contact :   chenm@big.ac.cn
'''

# Put the import lib here.
import os, re, argparse
import collections
import shutil

def HMMsearch(ppr_morf_orrm_oz_path, gene_class, input_file, output_file_path):
    """
    Searching proteins containing PPR, MORF, ORRM, and OZ hallmark domains.
    """

    # The dict of gene class and the path of corresponding hmm model.
    gene_class_hmm_model = {'PPR' : ppr_morf_orrm_oz_path + '/01.configuration/01.hmm_model/PPR.hmm',
                            'MORF' : ppr_morf_orrm_oz_path + '/01.configuration/01.hmm_model/MORF.hmm',
                            'ORRM' : ppr_morf_orrm_oz_path + '/01.configuration/01.hmm_model/ORRM.hmm',
                            'OZ' : ppr_morf_orrm_oz_path + '/01.configuration/01.hmm_model/OZ.hmm'}
    
    # Check whether the protein sequence file exists.
    if os.path.isfile(input_file):

        file_prefix_path = '.'.join(input_file.split('.')[:-1])
        file_prefix = file_prefix_path.split('/')[-1]

        # Searching PPR, or MORF, or ORRM, or OZ.
        if gene_class == 'MORF' or gene_class == 'ORRM' or gene_class == 'OZ':
            os.system('hmmsearch --domtblout %s/%s/01.hmmsearch_out/%s.out --noali -E 1e-10 --cpu 10 %s %s' \
                    %(output_file_path, file_prefix, file_prefix, gene_class_hmm_model[gene_class], input_file))
            
        if gene_class == 'PPR':
            os.system('hmmsearch --domtblout %s/%s/01.hmmsearch_out/%s.out --noali -E 0.1 --domE 100 --cpu 10 %s %s' \
                    %(output_file_path, file_prefix, file_prefix, gene_class_hmm_model[gene_class], input_file))


def Annotate_MORF_ORRM_OZ(ppr_morf_orrm_oz_path, gene_class, input_file, output_file_path):
    """
    Annotations: protein ID, hallmark domain (MORF, or RRM, or RanBP2 Znf) counts, and subcellular localization.
    """

    input_file_prefix_path = '.'.join(input_file.split('.')[:-1])
    input_file_prefix = input_file_prefix_path.split('/')[-1]

    for each_hmmsearch_out in os.listdir(os.path.join(output_file_path, input_file_prefix, '01.hmmsearch_out')):

        # Check whether the hmmsearch out file exists.
        if os.path.isfile(os.path.join(output_file_path, input_file_prefix, '01.hmmsearch_out', each_hmmsearch_out)):

            file_prefix = '.'.join(each_hmmsearch_out.split('.')[:-1])

            # The dict of file prefix and genes.
            file_prefix_gene = collections.defaultdict(list)

            # The dict of MORF_ORRM_OZ protein and motif counts.
            gene_motif_num = collections.defaultdict(int)

            for line in open(os.path.join(output_file_path, input_file_prefix, '01.hmmsearch_out', each_hmmsearch_out), 'r'):

                new_line = line.strip()

                if new_line[0] == '#':
                    continue

                else:

                    gene_id = re.split('\s+', new_line)[0]
                    hmmsearch_score = float(re.split('\s+', new_line)[13])

                    # Given that homologous domains (e.g. proteinase inhibitor I9) of MORF exists, the hmmsearch score is more than 40.
                    if gene_class == 'MORF' and hmmsearch_score > 40:
                        gene_motif_num[gene_id] += 1

                    if gene_class == 'ORRM' and hmmsearch_score > 0:
                        gene_motif_num[gene_id] += 1

                    if gene_class == 'OZ' and hmmsearch_score > 0:
                        gene_motif_num[gene_id] += 1

            # Seizing MORF_ORRM_OZ proteins and their hallmark domain counts.
            for gene_id, motif_num in gene_motif_num.items():
                file_prefix_gene[file_prefix].append(gene_id + '\t' + str(motif_num))
                
            # Reading the protein sequence file corresponding to hmmsearch out file.
            if os.path.isfile(input_file):

                # The dict of gene id and sequence.
                protein_id_sequence = collections.defaultdict(list)

                # Sequence of MORF_ORRM_OZ protein.
                seq_protein_morf_orrm_oz = open(os.path.join(output_file_path, input_file_prefix, '02.protein_seq', file_prefix + '.fa'), 'w')

                for line in open(input_file, 'r'):

                    new_line = line.strip()
                    if new_line[0] == '>':

                        protein_id = re.split('>', new_line)[1]
                        protein_id_sequence[protein_id].append('')

                    else:
                        protein_id_sequence[protein_id].append(new_line)

                # Seizing sequence of MORF_ORRM_OZ protein.
                for gene_id_count in file_prefix_gene[file_prefix]:

                    gene_id = gene_id_count.split('\t')[0]

                    if gene_id in protein_id_sequence.keys():
                        seq_protein_morf_orrm_oz.write('>' + gene_id + '\n' + ''.join(protein_id_sequence[gene_id]) + '\n')

                seq_protein_morf_orrm_oz.close()
                    
                # The dict of gene ID and subcellular localization.
                gene_id_subcellular_localization = {}

                # The MORF/ORRM/OZ protein sequence file that includes absolute path.
                seq_protein_morf_orrm_oz_file = os.path.join(output_file_path, input_file_prefix, '02.protein_seq', file_prefix + '.fa')

                # Prediction of subcellular localization
                os.system('targetp -fasta %s -format short -org pl' \
                            %(seq_protein_morf_orrm_oz_file))

                for line in open(os.path.join(ppr_morf_orrm_oz_path, file_prefix + '_summary.targetp2'), 'r'):

                    new_line = line.strip()

                    if new_line[0] == '#':
                        continue

                    else:
                        gene_id_subcellular_localization[re.split('\s+', new_line)[0]] = re.split('\s+', new_line)[1]
                    
                # The file of annotation
                annotation_out = open(os.path.join(output_file_path, input_file_prefix, '03.annotation_info', file_prefix + '.txt'), 'w')
                annotation_out.write("Protein_ID" + "\t" + "Hallmark_Domain_Counts" + "\t" + "Subcellular_Localization" + "\n")

                for gene_id_count in file_prefix_gene[file_prefix]:

                    gene_id = gene_id_count.split('\t')[0]
                    domain_count = gene_id_count.split('\t')[-1]
                
                    annotation_out.write(gene_id + '\t' + domain_count + '\t' + gene_id_subcellular_localization[gene_id] + '\n')

                annotation_out.close()


def MotifTypeLength(motif_type):
    """
    Given the PPR motif type, the canonical length will be returned.
    """
    
    CANONICAL_P_LENGTH = 35
    CANONICAL_P1_LENGTH = 35
    CANONICAL_P2_LENGTH = 35
    CANONICAL_S1_LENGTH = 31
    CANONICAL_S2_LENGTH = 32
    CANONICAL_SS_LENGTH = 31
    CANONICAL_L1_LENGTH = 35
    CANONICAL_L2_LENGTH = 36
    CANONICAL_E1_LENGTH = 34
    CANONICAL_E2_LENGTH = 34
    CANONICAL_EE_LENGTH = 135
    CANONICAL_DYW_LENGTH = 136
    CANONICAL_KPAKA_LENGTH = 135

    if motif_type == 'P':
        return CANONICAL_P_LENGTH
    
    elif motif_type == 'P1':
        return CANONICAL_P1_LENGTH
    
    elif motif_type == 'P2':
        return CANONICAL_P2_LENGTH
    
    elif motif_type == 'S1':
        return CANONICAL_S1_LENGTH

    elif motif_type == 'S2':
        return CANONICAL_S2_LENGTH

    elif motif_type == 'SS':
        return CANONICAL_SS_LENGTH

    elif motif_type == 'L1':
        return CANONICAL_L1_LENGTH

    elif motif_type == 'L2':
        return CANONICAL_L2_LENGTH
    
    elif motif_type == 'E1':
        return CANONICAL_E1_LENGTH
    
    elif motif_type == 'E2':
        return CANONICAL_E2_LENGTH
    
    elif motif_type == 'EE':
        return CANONICAL_EE_LENGTH

    elif motif_type == 'DYW':
        return CANONICAL_DYW_LENGTH

    elif motif_type == 'KPAKA':
        return CANONICAL_KPAKA_LENGTH


def FilterInferiorMotif(motif_info_1, motif_info_2):
    """
    If overlapping motifs exist, filter inferior motif according to hmmsearch score.
    """

    score1 = float(motif_info_1.split('~')[1])
    score2 = float(motif_info_2.split('~')[1])

    motif_type1 = motif_info_1.split('~')[0]
    motif_type2 = motif_info_2.split('~')[0]

    if motif_type1 == 'DYW' and motif_type2 == 'KPAKA':

        # The parameters derive from PPRFinder.
        if -0.45522599 * score1 + 0.52263719 * score2 - 5.28553775 > 0:
            return motif_info_1
        else:
            return motif_info_2
        
    if motif_type1 == 'KPAKA' and motif_type2 == 'DYW':

        # The parameters derive from PPRFinder.
        if -0.45522599 * score2 + 0.52263719 * score1 - 5.28553775 > 0:
            return motif_info_2
        else:
            return motif_info_1
        
    if score1 >= score2:
        return motif_info_2
    
    else:
        return motif_info_1


def PPRType(ppr_morf_orrm_oz_path, input_file, output_file_path):
    """
    Filter PPR motifs with low quality (HMMSearch), and ensure the type of PPR.
    """

    input_file_prefix_path = '.'.join(input_file.split('.')[:-1])
    input_file_prefix = input_file_prefix_path.split('/')[-1]

    for each_hmmsearch_out in os.listdir(os.path.join(output_file_path, input_file_prefix, '01.hmmsearch_out')):

        # Check whether the hmmsearch out file exists.
        if os.path.isfile(os.path.join(output_file_path, input_file_prefix, '01.hmmsearch_out', each_hmmsearch_out)):

            file_prefix = '.'.join(each_hmmsearch_out.split('.')[:-1])

            hmmsearch_out = os.path.join(output_file_path, input_file_prefix, '01.hmmsearch_out', each_hmmsearch_out)

            # The dict of PPR id and motif info (type, hmmsearch_score, hmm_from, hmm_to, align_from and align_to)
            ppr_id_motif_info = collections.defaultdict(list)

            for line in open(hmmsearch_out, 'r'):

                new_line = line.strip()
                
                if new_line[0] == '#':
                    continue

                else:
                    cols = re.split('\s+', new_line)

                    ppr_id = cols[0]
                    motif_type = cols[3]
                    hmmsearch_score = cols[13]
                    hmm_from = cols[15]
                    hmm_to = cols[16]
                    align_from = cols[17]
                    align_to = cols[18]

                    # Infer E+ motif from DYW or KPAKA motif.
                    if motif_type == 'DYW' or motif_type == 'KPAKA':

                        hmm_coverage = int(hmm_to) / MotifTypeLength(motif_type)

                        # The parameter derives from PPRFinder.
                        if hmm_coverage >= 0.97:
                            motif_type = cols[3]

                        else:
                            # 'EE' denotes 'E+'
                            motif_type = 'EE'

                    # Filter low-quality motifs.
                    if motif_type == 'DYW' and float(hmmsearch_score) >= 30:
                        ppr_id_motif_info[ppr_id].append(motif_type + '~' + hmmsearch_score + '~' + hmm_from + '~' + hmm_to + '~' + align_from + '~' + align_to)

                    elif motif_type == 'KPAKA' and float(hmmsearch_score) >= 30:
                        ppr_id_motif_info[ppr_id].append(motif_type + '~' + hmmsearch_score + '~' + hmm_from + '~' + hmm_to + '~' + align_from + '~' + align_to)

                    elif motif_type == 'SS' and float(hmmsearch_score) >= 10:
                        ppr_id_motif_info[ppr_id].append(motif_type + '~' + hmmsearch_score + '~' + hmm_from + '~' + hmm_to + '~' + align_from + '~' + align_to)

                    elif motif_type == 'P1' or motif_type == 'P2' or motif_type == 'S1' or motif_type == 'S2' or motif_type == 'P' or \
                    motif_type == 'L1' or motif_type == 'L2' or motif_type == 'E1' or motif_type == 'E2' or motif_type == 'EE':
                        
                        if float(hmmsearch_score) > 0:
                            ppr_id_motif_info[ppr_id].append(motif_type + '~' + hmmsearch_score + '~' + hmm_from + '~' + hmm_to + '~' + align_from + '~' + align_to)

                    else:
                        continue

            # New PPR_ID_Motif_INFO, sorted by align_from.
            Sorted_PPR_ID_Motif_INFO = collections.defaultdict(list)

            # Sort motifs by align_from.
            for ppr_id, motif_info in ppr_id_motif_info.items():

                # The list of motif align_from in a single PPR.
                motif_align_from_per_ppr = [int(per_motif_info.split('~')[4]) for per_motif_info in motif_info]

                # Sort align_from.
                sorted_index_sort_align_from = sorted(range(len(motif_align_from_per_ppr)), key = lambda i:motif_align_from_per_ppr[i])

                for index in sorted_index_sort_align_from:
                    Sorted_PPR_ID_Motif_INFO[ppr_id].append(motif_info[index])

            # The dict of PPR id and new motif information including motif type, hmmsearch score and inferred start position.
            PPR_ID_New_Motif_INFO = collections.defaultdict(list)

            # Filter overlapping motifs.
            for ppr_id, motif_info in Sorted_PPR_ID_Motif_INFO.items():

                PPR_ID_New_Motif_INFO[ppr_id] = []

                # Get out of the loop structure.
                get_out = False

                while True:

                    # The number of motifs including overlapping motifs.
                    motif_num = len(motif_info)

                    for motif_position in range(motif_num, 0, -1):

                        motif_index = motif_position - 1

                        if motif_index > 0:

                            # The information of motif1 and motif2.
                            motif_info_1 = motif_info[motif_index]
                            motif_info_2 = motif_info[motif_index - 1]

                            # Infer start of motif according to align_from and hmm_from.
                            motif_infer_start_1 = int(motif_info_1.split('~')[4]) - int(motif_info_1.split('~')[2]) + 1

                            motif_align_to_2 = int(motif_info_2.split('~')[5])

                            # Motif1 and motif2 are overlapping.
                            if motif_infer_start_1 <= motif_align_to_2:

                                motif_to_remove = FilterInferiorMotif(motif_info_1, motif_info_2)
                                motif_info.remove(motif_to_remove)

                                break

                            else:

                                new_motif_info = motif_info_1.split('~')[0] + '~' + motif_info_1.split('~')[1] + '~' + str(motif_infer_start_1)

                                # Filter redundant motifs.
                                if new_motif_info not in PPR_ID_New_Motif_INFO[ppr_id]:

                                    PPR_ID_New_Motif_INFO[ppr_id].append(new_motif_info)

                        else:
                            motif_info_1 = motif_info[motif_index]
                            motif_infer_start_1 = int(motif_info_1.split('~')[4]) - int(motif_info_1.split('~')[2]) + 1

                            # hmm_from exceeds ali_from.
                            if motif_infer_start_1 < 0:

                                motif_infer_start_1 = 1

                                PPR_ID_New_Motif_INFO[ppr_id].append(motif_info_1.split('~')[0] + '~' + motif_info_1.split('~')[1] + '~' + str(motif_infer_start_1))
                                PPR_ID_New_Motif_INFO[ppr_id] = list(reversed(PPR_ID_New_Motif_INFO[ppr_id]))

                                get_out = True

                            else:

                                PPR_ID_New_Motif_INFO[ppr_id].append(motif_info_1.split('~')[0] + '~' + motif_info_1.split('~')[1] + '~' + str(motif_infer_start_1))
                                PPR_ID_New_Motif_INFO[ppr_id] = list(reversed(PPR_ID_New_Motif_INFO[ppr_id]))

                                get_out = True
                    
                    if get_out == True:

                        break

            # The dict of PPR ID and its containing motifs.
            ppr_id_motifs = collections.defaultdict(list)

            for ppr_id, motif_info in PPR_ID_New_Motif_INFO.items():

                for each_motif in motif_info:

                    ppr_id_motifs[ppr_id].append(each_motif.split('~')[0])

            # The dict of protein sequence and id.
            protein_id_sequence = collections.defaultdict(list)

            for line in open(input_file, 'r'):

                if line[0] == '\n':
                    continue

                else:
                    new_line = line.strip()

                    if new_line[0] == '>':
                        protein_id = re.split('>| ', new_line)[1]
                        protein_id_sequence[protein_id].append('')

                    else:
                        protein_id_sequence[protein_id].append(new_line)

            # Protein sequence file containing PPR motifs.
            protein_seq_file_containing_motif = open(os.path.join(output_file_path, input_file_prefix, '02.protein_seq', file_prefix + '.fa'), 'w')

            for ppr_id, motif_info in ppr_id_motifs.items():

                protein_seq_file_containing_motif.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')

            protein_seq_file_containing_motif.close()
            
            # Sequence containing PPR motifs.
            protein_seq_containing_motif = os.path.join(output_file_path, input_file_prefix, '02.protein_seq', file_prefix + '.fa')

            # Prediction of subcellular localization
            os.system('targetp -fasta %s -format short -org pl' \
                        %(protein_seq_containing_motif))

            # The dict of PPR id and prediction of subcellular localization.
            gene_id_subcellular_localization = {}

            for line in open(os.path.join(ppr_morf_orrm_oz_path, file_prefix + '_summary.targetp2'), 'r'):

                new_line = line.strip()

                if new_line[0] == '#':
                    continue

                else:
                    gene_id_subcellular_localization[re.split('\s+', new_line)[0]] = re.split('\s+', new_line)[1]          

            # The annotation of PPR.
            ppr_annotation_file = open(os.path.join(output_file_path, input_file_prefix, '03.annotation_info', file_prefix + '.txt'), 'w')
            ppr_annotation_file.write("Protein_ID" + "\t" + "PPR_Subfamily_Subgroup" + "\t" + "Subcellular_Localization" + "\n")

            # Protein sequence file containing PPR motifs.
            # Note that PPR proteins with insufficient PPR motifs will be filtered.
            protein_seq_file_containing_motif_filtered = open(os.path.join(output_file_path, input_file_prefix, '02.protein_seq', file_prefix + '_filtered.fa'), 'w')

            for ppr_id, motif_info in ppr_id_motifs.items():

                if 'KPAKA' in motif_info:
                    protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                    ppr_annotation_file.write(ppr_id + '\t' + 'KPAKA' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                elif 'DYW' in motif_info:
                    protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                    ppr_annotation_file.write(ppr_id + '\t' + 'DYW' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                # elif 'EE' in motif_info and len(motif_info) >= 6 and motif_info.count('P')/len(motif_info) < 0.5:
                elif 'EE' in motif_info and 'E2' in motif_info and 'E1' in motif_info and len(motif_info) >= 6:
                    protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                    ppr_annotation_file.write(ppr_id + '\t' + 'E+' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                elif 'E2' in motif_info and 'E1' in motif_info and len(motif_info) >= 5:
                    protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                    ppr_annotation_file.write(ppr_id + '\t' + 'E2' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                elif 'E1' in motif_info and len(motif_info) >= 4:
                    protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                    ppr_annotation_file.write(ppr_id + '\t' + 'E1' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                elif 'P' in motif_info or 'P1' in motif_info or 'P2' in motif_info or 'L1' in motif_info or 'L2' in motif_info or \
                'S1' in motif_info or 'S2' in motif_info or 'SS' in motif_info:
                    
                    if len(motif_info) >= 3 and (motif_info.count('P') + motif_info.count('P1') + motif_info.count('P2'))/len(motif_info) < 0.5:
                        protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                        ppr_annotation_file.write(ppr_id + '\t' + 'PLS' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                    elif len(motif_info) >= 3 and (motif_info.count('P') + motif_info.count('P1') + motif_info.count('P2'))/len(motif_info) >= 0.5:
                        protein_seq_file_containing_motif_filtered.write('>' + ppr_id + '\n' + ''.join(protein_id_sequence[ppr_id]) + '\n')
                        ppr_annotation_file.write(ppr_id + '\t' + 'P' + '\t' + gene_id_subcellular_localization[ppr_id] + '\n')

                    else:
                        print(ppr_id + " will be discarded according to motif counts.")

                else:
                    print(ppr_id + " will be discarded according to motif counts.")

            protein_seq_file_containing_motif.close()
            ppr_annotation_file.close()


def main():
    """
    Pass parameters.
    """

    # Set parameters.
    parser = argparse.ArgumentParser(description = "Please input the right path/file and choose suitable parameters.")

    # The parameters of working path and gene type.
    parser.add_argument('--GeneType', '-gt', type = str, help = "Gene type: [ PPR | MORF | ORRM | OZ ].")
    parser.add_argument('--InputFile', '-ip', type = str, help = "The input file that includes absolute path.")
    parser.add_argument('--OutputPath', '-op', type = str, help = "The path of ouput file.")

    args = parser.parse_args()

    geneType = args.GeneType
    inputFile = args.InputFile
    outputPath = args.OutputPath

    WorkingPath = "./"

    # Seize the prefix of the input file.
    file_prefix_path = '.'.join(inputFile.split('.')[:-1])
    file_prefix = file_prefix_path.split('/')[-1]

    # Create sub-directory of output.
    os.system('mkdir -p %s/%s/01.hmmsearch_out %s/%s/02.protein_seq %s/%s/03.annotation_info' %(outputPath, file_prefix, outputPath, file_prefix, outputPath, file_prefix))

    HMMsearch(WorkingPath, geneType, inputFile, outputPath)

    if geneType == 'MORF' or geneType == 'ORRM' or geneType == 'OZ':
        Annotate_MORF_ORRM_OZ(WorkingPath, geneType, inputFile, outputPath)

    if geneType == 'PPR':
        PPRType(WorkingPath, inputFile, outputPath)

    all_output_dir = os.path.join(outputPath, file_prefix)
    shutil.make_archive(base_name = all_output_dir, format = 'zip', root_dir = all_output_dir)

if __name__ == '__main__':
    main()