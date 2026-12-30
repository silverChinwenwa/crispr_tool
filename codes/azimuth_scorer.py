
import numpy as np
import json
import sys
import StringIO

from azimuth.model_comparison import predict

def score_guides(sequences):
    if not sequences:
        return []

    validated_sequences = []
    for input_index, seq in enumerate(sequences):
        if not isinstance(seq, basestring):
            continue
        seq = seq.upper()
        if len(seq) != 30:
            #raise ValueError('Not up to 30 nucleotides')
            continue
        if [bp for bp in seq if bp not in {'A','G','C','T'}]:
            continue
        if seq[25:27] != 'GG':            
            continue
        validated_sequences.append((input_index, seq))
        
    if not validated_sequences:
        return []
    
    sequence_array = np.array(
    [seq for input_index, seq in validated_sequences]
    )
   

     # Capture Azimuth's console messages
    original_stdout = sys.stdout #This line saves the original destination so you can restore it later.
    captured_stdout = StringIO.StringIO()#Instead of displaying messages in your terminal, Python can write them into this temporary notebook.

    try:
        sys.stdout = captured_stdout#"From this point onward, send anything written to standard output (original_stdout) into captured_stdout instead of the terminal."

        predictions = predict(
            sequence_array,
            pam_audit=True,#enables Azimuth's PAM validation.
            length_audit=True #enables its sequence-length validation.
        )

    finally:
        sys.stdout = original_stdout #Restore the original standard output
        
    results = []

    for (input_index, each_sequence), score in zip(validated_sequences, predictions):
        results.append({
            'input_index': input_index,
            'sequence': each_sequence,
            'score': float(score)
        })

    return results
    
    
    
    
def main():

    try:
        payload = json.loads(sys.stdin.read()) #While sys.stdout sends information out of a program, sys.stdin receives information coming into it.
        #The json.loads converts the JSON-formatted string above into a Python dictionary object.
        
        sequences = payload["sequences"]#The key "sequences" from the dictionary identifies the value containing the list of 30-mers, so it retrieves that value and assigns it to the variable sequences

        if not isinstance(sequences, list): #If sequences is not a list, becausescore_guides() function expects a collection of sequences that it can iterate through and validate.
            raise ValueError("'sequences' must be a list")

        results = score_guides(sequences)# Send the sequences for scoring

        response = {"results": results} #Put the results into a dictionary

        sys.stdout.write(json.dumps(response) + "\n")#Send the results back to the bridge in json form
    except Exception as error: #This catches exceptions raised during the operations in the try block. The exception is stored in the variable error
        sys.stderr.write(str(error) + "\n")#Converts the error object into readable text. Sends the error message to standard error rather than standard output because your standard output is reserved for JSON results.
        sys.exit(1) #Terminates the program with exit code 1. An exit code of 0 conventionally means successful execution. A non-zero exit code indicates failure.

if __name__ == "__main__": #If this file is being executed directly, run the main() function. It assigns the special variable __name__ the value "__main__".
    main()


# This main() function is the communication interface between your Python 3.14 bridge and your Python 2.7 Azimuth scorer.
'''
Its responsibility is to coordinate the operations performed by azimuth scorer:
- Receive the input.
- Decode the input.
- Extract the sequences.
- Validate the input structure.
- Call Azimuth.
- Return the results.
'''



'''
BATCH PREDICTIONS
Sequence: ACGTGACCTGATCGTAGCTAGCTAAGGTCA | Score: 0.537570
Sequence: TGCAATGCCGTAGCTAACGTTGCATGGAAC | Score: 0.549149
Sequence: GCTACGTACGATTCGAGCTAACGTAGGCCG | Score: 0.771977
'''















'''

import numpy as np
import json
import sys
import StringIO

from azimuth.model_comparison import predict


def score_guides(sequences):
    """
    Score multiple 30-mer sequences using the original
    Azimuth V3 model without positional information.
    """

    if not sequences:
        return []

    validated_sequences = []

    for i, sequence in enumerate(sequences):

        if not isinstance(sequence, basestring):
            raise ValueError(
                "Sequence {} must be a string".format(i + 1)
            )

        sequence = sequence.upper()

        if len(sequence) != 30:
            raise ValueError(
                "Sequence {} must contain exactly 30 nucleotides".format(i + 1)
            )

        if any(base not in "ATCG" for base in sequence):
            raise ValueError(
                "Sequence {} contains invalid DNA characters".format(i + 1)
            )

        if sequence[25:27] != "GG":
            raise ValueError(
                "Sequence {} does not contain a valid NGG PAM".format(i + 1)
            )

        validated_sequences.append(sequence)

    sequence_array = np.array(validated_sequences)

    # Capture Azimuth's console messages to keep JSON output clean.
    original_stdout = sys.stdout
    captured_stdout = StringIO.StringIO()

    try:
        sys.stdout = captured_stdout

        predictions = predict(
            sequence_array,
            pam_audit=True,
            length_audit=True
        )

    finally:
        sys.stdout = original_stdout

    results = []

    for sequence, score in zip(validated_sequences, predictions):
        results.append({
            "sequence": sequence,
            "score": float(score)
        })

    return results


def main():

    try:
        # Read JSON input from standard input
        payload = json.loads(sys.stdin.read())

        sequences = payload["sequences"]

        if not isinstance(sequences, list):
            raise ValueError("'sequences' must be a list")

        results = score_guides(sequences)

        # Return JSON to standard output
        response = {"results": results}

        sys.stdout.write(json.dumps(response) + "\n")

    except Exception as error:
        sys.stderr.write(str(error) + "\n")
        sys.exit(1)


if __name__ == "__main__":
    main()


'''
