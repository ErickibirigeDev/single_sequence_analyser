import sys

LOW_GC_THRESHOLD = 40
HIGH_GC_THRESHOLD = 60

def read_fasta(filepath:str) -> tuple[str,str]:
  """
Read a single-record FASTA file.
Args:
     filepath (str): Path to the FASTA file.
Returns:
    tuple[str,str]: FASTA header and sequence.
Raises:
    FileNotFoundError: if the file does not exist.
    ValueError: if the FASTA structure is invalid,
    contains multiple records or has no sequence.
  """
  #The header is the ">" line that names the sequence.
  #None means "not found yet", so we can detect a missing header later.
  header = None

  #A FASTA sequence is split across many lines.
  #We collect each line in a list and join them once at the end.
  sequence_parts = []

#"with" opens and closes the file automatically, even if an error occurs.
#specify utf-8 enconding for consistent text file reading.
  with open(filepath,"r",encoding = "utf-8") as file:

#enumerate gives us the line number, so errors can say where the problem is.
#start=1 matches what a text editor shows (it counts from 1 not 0)
   for line_number, line in enumerate(file,start=1):

#removes white spaces and the newline characters at both ends of the line.
    line = line.strip()

    #skip blank lines.they carry no information.
    if not line:
      continue

#---Header line---
    if line.startswith(">"):

#This tool handles one record only
#A second header means the file holds multiple sequences.
#Stopping here is better than silently mixing them together.
      if header is not None:
        raise ValueError(f"Multiple FASTA records detected on line {line_number}.")

#line[1:] drops the ">"symbol, keeps only the description
      header = line[1:].strip()

#A line with only ">" and no description  is not a valid header.
      if not header:
        raise ValueError(f"Empty FASTA header on line {line_number}.")

#---Sequence line --- 
    else:
#Sequence line must come after the header.
#if the header is still None, the file is malformed.
        if header is None:
          raise ValueError(f"Sequence found before FASTA header on line {line_number}.")

#line.split() breaks the line at any whitespace,
#and "".join(...) glues pieces back together
        sequence_parts.append("".join(line.split()).upper())

#---Checks after reading the whole file---

#if the loop never found a ">" line, the file is not valid FASTA.
  if header is None:
    raise ValueError("No FASTA header found.")

#join all the cleaned lines into one continuous sequence string.
  sequence = "".join(sequence_parts)

#A header with no sequence under it is also invalid.
  if not sequence:
    raise ValueError("No sequence found.")

  return header,sequence

#SEQUENCE VALIDATION.

def validate_sequence(sequence:str)-> None:
  """
  Validate a DNA sequence.
  Checks whether the sequence contains only valid bases.
  Only uppercase A,T,G and C are accepted.
  Lowercase characters are rejected.
  Args:
      sequence: DNA sequence to validate
  Raises:
       ValueError: if the sequence is empty or contains invalid characters.
  """
  #Define the four accepted DNA bases
  valid_bases = "ATGC"

  if not sequence:
    raise ValueError("The DNA sequence is empty")

#Create an empty list to store invalid characters
  invalid_bases = []

  for base in sequence:
    #Find characters that are invalid and not already recorded
    if base not in valid_bases and base not in invalid_bases:
      invalid_bases.append(base)

#if invalid characters are found, prepare an error message
  if invalid_bases:
    invalid_characters = ", ".join(invalid_bases)

    raise ValueError(
       f"Invalid DNA characters detected: {invalid_characters}. "
    "Only A,T,G and C are accepted."
  )

#COUNTING BASES.

def count_bases(sequence:str)->dict[str,int]:
    """"Count how many times each DNA base appears in a sequence.
    Args:
         sequence(str): DNA sequence made of uppercase A,C,G and T.
    Returns:
         dict[str,int]: Number of each base,eg
         {"A":2,"G":3,"T":0,"C":1}.
         Bases that do not appear are counted as 0.
    Note:
        counting is case-sensitive, so lowercase bases are not counted.
        Run validate_sequence() first to make sure the sequence is valid.
        """
    return {"A":sequence.count("A"),
            "G":sequence.count("G"),
            "C":sequence.count("C"),
            "T":sequence.count("T")}

#GC Content

def calculate_gc_content(sequence:str)->float:
    """"
    Calculate the GC content of a DNA sequence.
    GC content is the percentage of bases that are G or C:
    (G count + C count)/total bases*100
    Args:
        sequence (str): DNA sequence of uppercase A,C,G and T.
    Returns:
        float: GC percentage between 0 and 100.
    Raises:
        ValueError: If the sequence is empty.
    """
    if len(sequence) == 0:
        raise ValueError("Cannot calculate GC content of an empty sequence")
    gc_count = sequence.count("G") + sequence.count("C")
    total_bases = len(sequence)
    gc_content = (gc_count/total_bases)*100
    return gc_content

#REVERSE COMPLEMENT
def reverse_complement(sequence:str)-> str:
  """
  Calaculate the reverse complement of a DNA sequence.
  Args:
      sequence: A validated DNA sequence containing uppercase A,T,G and C.
  Returns:
      The reverse complement as a string.
      An empty string is returned if the input is empty.
  Raises:
      ValueError: If an unsupported nucleotide is encountered.
  """
  complement = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G"
  }
  complementary_bases = []

  for base in sequence:
    if base not in complement:
      raise ValueError(f"Invalid nucleotide: {base}. "
                       "Only A, T, G and C are supported.")

    complementary_bases.append(complement[base])
  complementary_sequence = "".join(complementary_bases)
  return complementary_sequence[::-1]

#CLASIFYING GC CONTENT

def classify_gc_content(gc_percentage:float)-> str:
  """
  classify the GC content into low,
  moderate, or high categories.
  Args:
      gc_percentage(float): GC percentage expressed as a value
       between 0 and 100, not as fraction.
  Returns:
      str: GC content classification:
          -Low: below 40%
          -Moderate: 40% to 60% (inclusive)
          -high: above 60%
  Raises:
       ValueError: if the GC percentage is outside the range 0-100.
  Note:
     These cut-offs are a rough convention for classification
     and are not a universal biological standard.
  """

  if not 0 <= gc_percentage <= 100:
    raise ValueError(
      f"GC percentage must be between 0 and 100, "
      f"got {gc_percentage}."
    )
  if gc_percentage > HIGH_GC_THRESHOLD:
    return "High GC content"
  elif gc_percentage >= LOW_GC_THRESHOLD:
    return "Moderate GC content"
  else:
    return "Low GC content"

#ANALYSE SEQUENCE

def analyse_sequence(sequence:str)->dict:
  """
  Analyse a validated DNA sequence and return its statistics.
  Args:
      sequence(str): Avalidated DNA sequence.
  Returns:
      dict:A dictionary containing sequence length,base counts,
      base percentages,GC content,AT content and GC class.
  Raises:
      ValueError:if the sequence is empty,passed through from
      calculate_gc_content().
  """

  length = len(sequence)
  base_counts = count_bases(sequence)
  gc_content = calculate_gc_content(sequence)
  at_content = 100 - gc_content
  gc_class = classify_gc_content(gc_content)
  base_percentages = {}

  for base,count in base_counts.items():
    percentage = (count/length)*100
    base_percentages[base] = percentage

  return{
    "length":length,
    "base_counts":base_counts,
    "base_percentages":base_percentages,
    "gc_content":gc_content,
    "at_content":at_content,
    "gc_class":gc_class
  }

#GENERATING THE REPORT
def generate_report(header:str,results:dict)->str:
  """
  Generate a formatted DNA sequence analysis report
  Args:
     header(str):FASTA sequence header.
     results(dict):Results returnedby analyse_sequence().
  Returns:
     str:A formatted multi-line report.
  Note:
     This function only formats exixting results.
     it does not calculateor print anything.
  """
  lines = [
    "==============================",
    "DNA SEQUENCE ANALYSIS REPORT",
    "==============================",
    f"Header : {header}",
    f"Length : {results['length']:,} bp",
    "",
    "Base composition",
  ]
  for base, count in results["base_counts"].items():
    percentage = results["base_percentages"][base]
    lines.append(f" {base} : {count:,} ({percentage:.2f}%)")

  lines.extend([
      "",
      f"GC content : {results['gc_content']:.2f}%",
      f"AT content : {results['at_content']:.2f}%",
      f"GC class   : {results['gc_class']}",
      f"Note: classification uses a rough "
      f"{LOW_GC_THRESHOLD}% / {HIGH_GC_THRESHOLD}% convention.",
      ])
  return "\n".join(lines)

def main():
  """Read a FASTA file from the commandline
  and print an analysis report."""

  if len(sys.argv) < 2:
    print("Usage: python sequence_analyser.py <fasta_file>")
    sys.exit(1)

  filepath = sys.argv[1]

  try:
    header,sequence = read_fasta(filepath)
    validate_sequence(sequence)
    
    results = analyse_sequence(sequence)
    report = generate_report(header,results)
    print(report)

    reverse_comp = reverse_complement(sequence)
    print()
    print(f"Reverse complement (first 50 of {len(reverse_comp):,} bases):")
    print(reverse_comp[:50])

#Raised by open() when the file path is wrong.
  except (ValueError,OSError) as error:
    print(f"Error:{error}")
    sys.exit(1)
    
#this block runs only when the file is executed directly (python sequence_analyser.py)
# It does NOT run when another file imports read_fasta,
# which makes the function safe to reuse and test.   

if __name__== "__main__":
  main()

