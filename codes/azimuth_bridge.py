import json
import os
import subprocess
from pathlib import Path


present_file = Path(__file__).resolve().parent
virtual_environment_path = Path(r'C:\Users\HP\Desktop\SILVER MEDIA LAB\ML & Data studies\CRISPR\crispr_tool\.venv-azimuth\Scripts\python.exe')
scoring_file_path = Path(r'C:\Users\HP\Desktop\SILVER MEDIA LAB\ML & Data studies\CRISPR\crispr_tool\azimuth_scorer.py')


def score_guides(sequences):

    # Confirm that the required files exist
    if not virtual_environment_path.is_file():
        raise FileNotFoundError("Python 2.7 interpreter not found")

    if not scoring_file_path.is_file():
        raise FileNotFoundError("Azimuth scorer script not found")

    # Convert sequences into JSON
    payload = json.dumps({"sequences": sequences})


# Launching the Python 2.7 Azimuth scoring script, communicating with it, checking whether it succeeded, and retrieving the prediction results
    # Prepare the environment for the subprocess
    environment = os.environ.copy() #I want the new Python 2.7 process to inherit the relevant environment settings from your current Python 3.14 process. This creates a copy of those existing settings.
    environment["MPLBACKEND"] = "Agg" #Perform the necessary plotting operations without trying to open a graphical window. Azimuth uses Matplotlib internally in some of its supporting code.Without this setting, Matplotlib might attempt to use a graphical interface such as Tkinter, which causes problems.

    # Execute the Python 2.7 scoring script
    process = subprocess.run(   #The calling program is Python 3.14. The external program is your Python 2.7 Azimuth scorer.
        [str(virtual_environment_path), str(scoring_file_path)],
        input=payload,  #Send the input payload = json.dumps({"sequences": sequences})   This converted your sequence list into JSON text. The input argument sends that JSON text to the Python 2.7 script through its standard input (stdin). Inside azimuth_scorer.py, this is received by:
        capture_output=True,  #This tells Python to capture both output streams from the subprocess:- Standard output (stdout). - Standard error (stderr).
        text=True, #This tells Python to decode the captured input and output as text strings rather than handling them as raw bytes.
        cwd=str(present_file), #current working directory. It tells the subprocess which directory it should operate from when the script starts.  present_file identifies the directory containing your current bridge file.
        env=environment  #This argument passes those environment settings to the Python 2.7 subprocess. So Python 2.7 scorer inherits the settings, including the Matplotlib backend configuration.
    )

    # Check whether the scoring script encountered an error
    if process.returncode != 0:
        raise RuntimeError(process.stderr.strip()) #process.stderr retrieves the error message captured from the Python 2.7 process..strip() removes unnecessary whitespace, including leading and trailing newline characters.

    # Convert the returned JSON into a Python dictionary
    response = json.loads(process.stdout) #This is the reverse of what happened when you initially sent the sequences.
    
    if "results" not in response:
        raise ValueError("Azimuth scorer did not return results")

    return response["results"] #Retrieve that list and return it to whichever part of your Python 3.14 program called score_guides()
