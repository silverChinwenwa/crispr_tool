from azimuth_bridge import score_guides
import csv
import os
import numpy as np
import pandas as pd


#Opening the file: Homo sapiens chromosome 1, GRCh38 reference primary assembly | GenBank: CM000663.2
new_file = []
with open('crispr_tool/data/human_dna_sequence.fasta', 'r', encoding='utf-8') as file:
    for line in file:
#Removing the text header starting with '>'       
        if '>' in line:
            continue
        else:
            new_file.append(line.strip('\n'))
            
#changing it back to a string            
human_dna = ''.join(new_file)
print('Reading the human dna sequence')
print(len(human_dna)) #248956422
print('First 500 human dna nucleotides')
print(human_dna[:500]) #NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN....
print('Last 500 sequences')
print(human_dna[-500:])#NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN.....
        
#Checking for lower case characters
lower_char = human_dna.islower()
print(lower_char)#False

#Checking if characters outside N, A, C, T, G
first_set = set(human_dna)
second_set = {'A', 'C', 'G', 'T'}
new_set= first_set - second_set
print('All the characters asides A G T C in the sequence')
print(new_set) #{'N', 'M', 'R'}

#Counting all extra factors besides 'AGTC'
print(human_dna.count('N'))#18475408
print(human_dna.count('M'))#1
print(human_dna.count('R'))#1


#human_dna = human_dna.replace('N', '')
print('Dna sequence length index after N')
after_n = human_dna.lstrip('N')
print(after_n[:1])#T
#Finding the index of the first non-N character
print(human_dna.find('T'))#Position : 10000
#Printing the first 100 nucleotides after N
print(human_dna[10000:10100]) #TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAAC



def find_pam(human_sequence):
    
    #Forward
    #scan for PAM sites on the forward 5' 3', looking for NGG
    if 'AGG' in human_sequence and 'TGG' in human_sequence and 'CGG' in human_sequence and 'GGG' in human_sequence:
        print('Forward PAM sites found')
    else:
        print('No PAMs')


    # Getting the indexes of all PAM sites and the list of PAMS
    forw_pam_seq = []
    forw_pams = [] 
    for index, forw_site in enumerate(range(len(human_sequence))):
        forw_site = human_sequence[forw_site:forw_site+3]
        if forw_site == 'AGG' or forw_site == 'CGG' or forw_site == 'TGG' or forw_site == 'GGG':
            forw_pams.append(index)
            forw_pam_seq.append(forw_site)
        else:
            continue
         
    
    #Backward strand
    #scan for PAM sites on the backward 3' 5', looking for CCN
    if 'CCA' in human_sequence and 'CCG' in human_sequence and 'CCC' in human_sequence and 'CCT' in human_sequence:
        print('Backward strand PAM sites found')
    else:
        print('No PAMs')

    rev_pam_seq = []
    rev_pams = [] 
    for index, rev_site in enumerate(range(len(human_sequence))):
        rev_site = human_sequence[rev_site:rev_site+3]
        if rev_site == 'CCA' or rev_site == 'CCG' or rev_site == 'CCC' or rev_site == 'CCT':
            rev_pams.append(index)
            rev_pam_seq.append(rev_site)
        else:
            continue
    
    #return f'Forward pam index: {forw_pams[:30]}, \nForward pam sequences: {forw_pam_seq[:30]}, \n Backward pam index: {rev_pams[:30]}, \nBackward pam sequences: {rev_pam_seq[:30]}'
    return forw_pams, forw_pam_seq, rev_pams, rev_pam_seq
      
f_pam, f_pam_seq, r_pam, r_pam_seq = find_pam(human_dna)
print(f_pam[:5])    
print(f_pam_seq[:5])    
print(r_pam[:5])    
print(r_pam_seq[:5]) 
print(len(f_pam))   
print(len(f_pam_seq))
print(len(r_pam)) 
print(len(r_pam_seq))   

  
   
        
    
def guide_design(forwardpams, reversepams):
    #FORWARD    
    # Guide design - To find the 20-nt before all the PAM sites found above on the forward 5' 3'
    forw_sg_guide_dna = []
    for forw_guide_seq in forwardpams:
        forw_calc_guide_seq = forw_guide_seq - 20
        forw_main_seq = human_dna[forw_calc_guide_seq:forw_calc_guide_seq + 20]
        forw_sg_guide_dna.append(forw_main_seq)
    
   
    # Creating the rna complement from the complements above on the forward strand 5' 3'
    forw_rna_complement_list = []
    for forw_dna_complement in forw_sg_guide_dna:
        forw_rna_guide = forw_dna_complement.replace('T', 'U')
        forw_rna_complement_list.append(forw_rna_guide)
    
        
    #BACKWARD
    # To find the 20-nt before all the PAM sites found above on the backward 3' 5'

    rev_sg_guide_dna = []
    for rev_guide_seq in reversepams:
        rev_calc_guide_seq = rev_guide_seq + 3
        rev_main_seq = human_dna[rev_calc_guide_seq : rev_calc_guide_seq + 20]
        #rev_main_seq = human_dna[rev_guide_seq:rev_guide_seq + 22]
        rev_sg_guide_dna.append(rev_main_seq)
    
    
    # Finding the complement of all the nucleotides on the forward strand 5' 3', i.e., A-T, C-G
    rev_complement_dna_list = []
    for rev_sequence in rev_sg_guide_dna:
        if 'A' in rev_sequence or 'T' in rev_sequence or 'C' in rev_sequence or 'G' in rev_sequence:
            rev_replace_bp = str.maketrans({'A':'T', 'T':'A', 'C':'G', 'G':'C'})
            rev_complement_seq = rev_sequence.translate(rev_replace_bp)
            rev_complement_dna_list.append(rev_complement_seq)   
    

    # Creating the reverse complement of all complement on backward strand 3' 5'
    rev_reverse_complement = []
    for rev_reverse in rev_complement_dna_list:
        rev_dna_seq_reverse = rev_reverse[::-1]
        rev_reverse_complement.append(rev_dna_seq_reverse)

    # Creating the rna complement from the complements above on the forward strand 3' 5'
    rev_rna_complement_list = []
    for rev_dna_complement in rev_reverse_complement:
        rev_rna_guide = rev_dna_complement.replace('T', 'U')
        rev_rna_complement_list.append(rev_rna_guide)
    
    #print(f'The 20-nt before the PAM sites on the forward strand: {forw_sg_guide_dna[:5]} \nThe complement base pairs of the 20-nt above: {forw_complement_dna_list[:5]} \nThe reversed sequences of the complement base pairs on the forward strand: {forw_reverse_complement[:5]} \nThe rna sequenced from the reversed sequences above: {forw_rna_complement_list[:5]} \nThe 20-nt after the PAM sites on the backward strand: {rev_sg_guide_dna[:5]} \nThe complement base pairs of the 20-nt above on Backward strand: {rev_complement_dna_list[:5]} \nThe reversed sequences of the complement base pairs on the backward strand: {rev_reverse_complement[:5]} \nThe rna sequenced from the reversed sequences above: {rev_rna_complement_list[:5]}')
    return forw_sg_guide_dna, forw_rna_complement_list, rev_sg_guide_dna, rev_complement_dna_list, rev_reverse_complement, rev_rna_complement_list

my_seqs = guide_design(f_pam, r_pam)
#print(my_seqs[:5])

ff_guide, ff_rna, fr_guide, fr_comp, fr_reverse, fr_rna = my_seqs
print(ff_guide[:5])
print(ff_rna[:5])
print(fr_guide[:5])
print(fr_comp[:5])
print(fr_reverse[:5])
print(fr_rna[:5])



# Sequence filtering
# To find viable sequences, GC content (40-60%), poly-T sequences, Extreme nucleotide composition
def filter(forw_rna, back_rna):
    
    #For forward sequences
    forw_corrected_rna_sequences = []
    for rna in forw_rna:
        #All characters should be strings
        if not isinstance(rna, str):
            continue
        
        #Making sure the length is 20
        if len(rna) != 20:
            continue
                
        
        g_contents = rna.count('G')
        c_contents = rna.count('C')
        a_contents = rna.count('A')
        u_contents = rna.count('U')
        
        
        #GC content
        gc_contents = round(((g_contents + c_contents)/ len(rna)) * 100) 
        if gc_contents >= 40 and gc_contents <= 60:
            pass
        else:
            continue
        
        #Excluding the non base characters
        if 'R' in rna or 'M' in rna or 'N' in rna:
            continue
        
        if not all(base in 'ACGU' for base in rna):
            continue
        
        #Poly T
        #Four or more consecutive U nucleotides (UUUU) = flag or reject.  
        if 'UUUU' in rna:
            continue
            
        #Homopolymer flagging
        if ('G' * 5) in rna or ('C' * 5) in rna or ('U' * 5) in rna or ('A' * 5) in rna:
            continue
                
        #Extreme composition
        if a_contents >= 15 or c_contents >= 15 or g_contents >= 15 or u_contents >= 15:
            continue
        
        forw_corrected_rna_sequences.append(rna)
        
    print('Forward strand: The filtered sequence with good GC, no poly-T, or extreme nucleotides')   
    print(forw_corrected_rna_sequences[:5])


    #For Backward sequences
    rev_corrected_rna_sequences = []
    for rna in back_rna:
        g_contents = rna.count('G')
        c_contents = rna.count('C')
        a_contents = rna.count('A')
        u_contents = rna.count('U')
        
         #All characters should be strings
        if not isinstance(rna, str):
            continue
        
        #Making sure the length is 20
        if len(rna) != 20:
            continue
        
        #GC content
        gc_contents = round(((g_contents + c_contents)/ len(rna)) * 100) 
        if gc_contents >= 40 and gc_contents <= 60:
            pass
        else:
            continue
        
        #Excluding the non base characters
        if 'R' in rna or 'M' in rna or 'N' in rna:
            continue
        
        #Poly T
        #Four or more consecutive U nucleotides (UUUU) = flag or reject.  
        if 'UUUU' in rna:
            continue
            
        #Homopolymer flagging
        if ('G' * 5) in rna or ('C' * 5) in rna or ('U' * 5) in rna or ('A' * 5) in rna:
            continue
                
        #Extreme composition
        if a_contents >= 15 or c_contents >= 15 or g_contents >= 15 or u_contents >= 15:
            continue
        
        
        rev_corrected_rna_sequences.append(rna) 
        
    print('Backward: The filtered sequence with good GC, no poly-T, or extreme nucleotides')     
    print(rev_corrected_rna_sequences[:5])
    
    return forw_corrected_rna_sequences, rev_corrected_rna_sequences


filtered_sequences = filter(ff_rna, fr_rna)
#print(filtered_sequences[:5])

fc_rna, rc_rna = filtered_sequences

print(fc_rna[:5])
print(rc_rna[:5])





#30-nt context preparation
#Add the appropriate flanking sequences and PAM in the correct orientation
# The 30 nucleotide sequence needed for Azimuth on target scoring



def thirty_nucleotide(forward_pams, reverse_pams):
    batch_size = 50000
    output_file = "azimuth_on-target_scores_resumable.csv"

    scored_guides = set()
    # CHECK PREVIOUSLY SCORED GUIDES
    if os.path.exists(output_file):

        with open(output_file, "r", newline="", encoding="utf-8") as file:

            reader = csv.DictReader(file)

            for row in reader:

                try:
                    if not all(row.get(field) for field in
                               ["index", "strand", "sequence", "score"]):
                        continue

                    int(row["index"])
                    float(row["score"])

                    scored_guides.add(
                        (int(row["index"]), row["strand"])
                    )

                except (ValueError, TypeError):
                    continue

    print("Previously scored guides:", len(scored_guides))


    # PREPARE CSV FILE
    file_exists = (
        os.path.exists(output_file)
        and os.path.getsize(output_file) > 0
    )

    batch = []

    total_valid = 0
    total_skipped = 0
    total_written = 0


    with open(output_file, "a", newline="", encoding="utf-8") as file:

        writer = csv.DictWriter(
            file,
            fieldnames=["index", "strand", "sequence", "score"]
        )

        if not file_exists:
            writer.writeheader()
            file.flush()
            os.fsync(file.fileno())


        # BATCH SCORING FUNCTION
        def score_batch(batch):

            if not batch:
                return 0

            batch_sequences = [item[1] for item in batch]

            predictions = score_guides(batch_sequences)

            written = 0

            for result in predictions:

                original = batch[result["input_index"]]

                writer.writerow({

                    "index": original[0],
                    "strand": original[2],
                    "sequence": result["sequence"],
                    "score": result["score"]

                })

                scored_guides.add(
                    (original[0], original[2])
                )

                written += 1

            file.flush()
            os.fsync(file.fileno())

            return written


        # FORWARD STRAND
        for nucleotide in forward_pams:

            if nucleotide < 24 or nucleotide + 6 > len(human_dna):
                total_skipped += 1
                continue

            if (nucleotide, "forward") in scored_guides:
                continue

            start = nucleotide - 24

            sequence = human_dna[start:nucleotide + 6]

            if len(sequence) != 30:
                total_skipped += 1
                continue

            if any(bp not in {"A", "T", "C", "G"} for bp in sequence):
                total_skipped += 1
                continue

            batch.append((nucleotide, sequence, "forward"))

            total_valid += 1

            if len(batch) == batch_size:

                written = score_batch(batch)

                total_written += written

                print(
                    "Forward strand: scored {} new guides".format(
                        total_written
                    )
                )

                batch = []


        # SCORE REMAINING FORWARD GUIDES
        if batch:

            written = score_batch(batch)

            total_written += written

            print(
                "Forward strand completed: {} new guides scored".format(
                    total_written
                )
            )

            batch = []


        # REVERSE STRAND
        for nucleotide in reverse_pams:

            if nucleotide < 3 or nucleotide + 27 > len(human_dna):
                total_skipped += 1
                continue

            if (nucleotide, "reverse") in scored_guides:
                continue

            start = nucleotide - 3

            complete = human_dna[start:nucleotide + 27]

            reverse_sequence = complete.translate(
                str.maketrans("ATCG", "TAGC")
            )[::-1]

            if len(reverse_sequence) != 30:
                total_skipped += 1
                continue

            if any(bp not in {"A", "T", "C", "G"}
                   for bp in reverse_sequence):
                total_skipped += 1
                continue

            batch.append((nucleotide, reverse_sequence, "reverse"))

            total_valid += 1

            if len(batch) == batch_size:

                written = score_batch(batch)

                total_written += written

                print(
                    "Reverse strand: scored {} new guides".format(
                        total_written
                    )
                )

                batch = []


        # SCORE REMAINING REVERSE GUIDES
        if batch:

            written = score_batch(batch)

            total_written += written


    print("\nAzimuth scoring session completed.")

    print("New valid guides processed:", total_valid)
    print("New predictions written:", total_written)
    print("Invalid or out-of-bounds candidates:", total_skipped)
    print("Previously scored guides:", len(scored_guides) - total_written)
    print("Total guides recorded:", len(scored_guides))
    print("Output file:", output_file)

    return output_file


create_30nt = thirty_nucleotide(f_pam, r_pam)
print("Results saved to:", create_30nt)




# Using .\cas-offinder.exe for off-target scoring
scored_csv = 'azimuth_on-target_scores_resumable.csv'
data = pd.read_csv('azimuth_on-target_scores_resumable.csv', sep=',')
print(data.head())

top_5000 = data.sort_values('score', ascending=False).head(5000).copy()   

spacer_20nt = []
score_pams = []

def on_score_sorting(file):
    
    for row in top_5000['sequence']:
        actual_seq = row[4:24]
        spacer_20nt.append(actual_seq)
    top_5000['spacer_20nt'] = spacer_20nt

    for pam in top_5000['sequence']:
        actual_pam = pam[24:27]
        score_pams.append(actual_pam)
    top_5000['pams'] = score_pams
    
            
    sorted_on_target = pd.DataFrame(top_5000)
    sorted_on_target.to_csv('Top-on-scored-sequences.csv', index=False)
    
    return sorted_on_target

on_score_sorting(top_5000)


for_offinder = pd.read_csv('Top-on-scored-sequences.csv', sep=',')
print(for_offinder.head())

for_offinder = for_offinder.drop_duplicates(subset=['spacer_20nt'])
for_offinder.to_csv("Off-scored-sequences.csv", index=False)
print(for_offinder.head())


# Creating the input file for Cas-offinder
    
with open('input.txt', 'w', encoding='utf-8') as input_file:
    input_file.write('chr1_for_off_target\n')
    input_file.write('NNNNNNNNNNNNNNNNNNNNNGG\n')
    for seqs in for_offinder['spacer_20nt']:
        input_file.write(seqs + 'NNN 3\n')
        
        
# Creating the  ranked Guide RNA csv

output_file = pd.read_csv('output.txt', sep='\t', skiprows = 2, header=None)
columns_for_rank = ['Id', 'Bulge_Type', 'crRNA', 'DNA', 'Chromosome', 'Location', 'Direction', 'Mismatches', 'Bulge_Size']
output_file.columns = columns_for_rank
print(output_file.head())

def ranking(file):
    
    output_file['20-nts'] = output_file['crRNA'].str[:20]
    
    # Count hits per spacer
    counting_off_target = output_file['20-nts'].value_counts()
    for_offinder['off-target-count'] = (for_offinder['spacer_20nt'].map(counting_off_target).fillna(0).astype(int) - 1).clip(lower=0)
    
    ranked_guides = for_offinder[for_offinder['off-target-count'] <= 2]
    final_ranked_guides = ranked_guides.sort_values('score', ascending=False) 
    final_ranked_guides.to_csv('Final-Ranked-Guide-RNAs.csv', index=False)  
 
    return final_ranked_guides

ranking(output_file)
