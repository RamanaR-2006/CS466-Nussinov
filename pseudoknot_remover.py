import os

# folder where dbn files from bpRNA are kept
data_folder = r"dbnFiles/"
# folder where dbn files without pseudoknots will be copied to
destination_folder = r"dbnFiles_noPseudoknots/"

for e in os.scandir(data_folder):
    if e.is_file():
        with open(e.path, "r") as f:
            text = f.read()
            # removes sequences that contain [], used in bpRNA to denote pseudoknots
            if "[" not in text and "]" not in text:
                dst_path = destination_folder + e.name
                with open(dst_path, 'w') as f2:
                    f2.write(text)
