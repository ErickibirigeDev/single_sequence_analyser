# Tests for sequence_analyser.py
# Run from the project folder with: python test_sequence_analyser.py
# Prints "All tests passed." If every check succeeds.

from sequence_analyser import (
    read_fasta,count_bases,
    calculate_gc_content,validate_sequence
    ,reverse_complement,classify_gc_content,
    analyse_sequence,generate_report)

GENOME = "data/mito_CP139510.fasta"

#Tests sequence, header and length

def test_read_fasta_returns_header_and_sequence_length():

    header,sequence = read_fasta(GENOME)
    assert len(sequence) == 16570
    assert header == "CP139510.1 Homo sapiens isolate NA24385 mitochondrion, complete genome"


#Test missing fasta header

def test_missing_header_raises_value_error():
    
    with open("tests/fixtures/no_header.fasta","w") as f:
        f.write("ACGT\n")

    try:
        read_fasta("tests/fixtures/no_header.fasta")
        assert False, "Expected ValueError"
    except ValueError:
        pass #correct: the error was raised

#Test missing FASTA file

def test_missing_fasta_file_raises_file_not_found_error():

    try:
        read_fasta("does_not_exist.fasta")
        assert False, "Expected FileNotFoundError"
    except FileNotFoundError:
        pass

#Test an empty header.

def test_empty_header_raises_value_error():
    with open("tests/fixtures/empty_header.fasta","w") as f:
        f.write(">\nACGTACGT\n")
    try:
        read_fasta("tests/fixtures/empty_header.fasta")
        assert False, "Expected ValueError"
    except ValueError:
        pass

#Test sequence before header.

def test_sequence_before_header_raises_value_error():
    with open("tests/fixtures/sequence_before_header.fasta","w") as f:
        f.write("ACGTGCGT\n")
        f.write(">Human_mito_DNA\n")
    try:
        read_fasta("tests/fixtures/sequence_before_header.fasta")
        assert False, "expected ValueError"
    except ValueError:
        pass

#Testimg multiple Fasta records

def test_multiple_records_raise_value_error():
    with open("tests/fixtures/multiple_records.fasta","w") as f:
        f.write(">Sequence_1\n")
        f.write("ATGCATGC\n")
        f.write(">Sequence_2\n")
        f.write("ATGCGTGC\n")

    try:
        read_fasta("tests/fixtures/multiple_records.fasta")
        assert False, "Expected ValueError"
    except ValueError:
        pass

#Test an empty sequence

def test_empty_sequence_raises_value_error():
    with open("tests/fixtures/empty_sequence.fasta","w") as f:
        f.write(">Human_mito_DNA\n")
    try:
        read_fasta("tests/fixtures/empty_sequence.fasta")
        assert False, "Expected ValueError"
    except ValueError:
        pass

#test for count bases.

def test_count_bases_small():
    result = count_bases("AACG")
    assert result == {"A":2,"C":1,"G":1,"T":0}

#empty sequence
def test_count_bases_empty():
    result = count_bases("")
    assert result == {"A":0,"G":0,"C":0,"T":0}

#real genome
def test_count_bases_genome():
    header,sequence = read_fasta(GENOME)
    result = count_bases(sequence)
    assert result == {"A":5118,"G":2175,"C":5183,"T":4094}
    assert sum(result.values()) == len(sequence)

#TEST FOR GC CONTENT
#small tests
def test_gc_all_gc():
    assert calculate_gc_content("GGCC") == 100
def test_gc_no_gc():
    assert calculate_gc_content("ATAT") == 0
def test_gc_half():
    assert calculate_gc_content("ACGT") == 50

#the real genome
def test_gc_genome():
    header,sequence = read_fasta(GENOME)
    result = calculate_gc_content(sequence)
    assert round(result,2) == 44.41

#the error case
def test_gc_empty_raises():
    try:
        calculate_gc_content("")
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "empty" in str(error)

#TEST FOR SEQUENCE VALIDATION
#a valid sequence(no error expected)

def test_validate_valid_sequence():
    validate_sequence("ACGTACGT")

#an invalid sequence
def test_validate_rejects_n():
    try:
        validate_sequence("ACGTN")
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "detected: N" in str(error)
        assert "N. Only" in str(error)

#test for validate rejects x
def test_validate_rejects_x():
    try:
        validate_sequence("ACGTX")
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "detected: X" in str(error)

#test for validate rejects lowercase
def test_validate_rejects_lowercase():
    try:
        validate_sequence("acgt")
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "detected: a, c, g, t" in str(error)

#test validate rejects empty
def test_validate_rejects_empty():
    try:
        validate_sequence("")
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "empty" in str(error)

#REVERSE COMPLEMENT TESTS

def test_reverse_complement_small():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AAAA") == "TTTT"
    assert reverse_complement("GGCC") == "GGCC"

#Empty input
def test_reverse_complement_empty():
    assert reverse_complement("") == ""

#The double reverse rule
def test_reverse_complement_twice_returns_original():
    sequence = "ATGCGATTACA"
    assert reverse_complement(reverse_complement(sequence))

#checking it with the real GENOME,
#the double reverse rule.
def test_reverse_complement_genome():
    header,sequence = read_fasta(GENOME)
    result = reverse_complement(sequence)

    #1.Same length as the original
    assert len(result) == len(sequence)
    #2.The last 10 bases come from the first 10 bases of the original
    assert result[-10:] == "CTACATAAAC"
    #3.Reversing the complement twice returns the original
    assert reverse_complement(result) == sequence
    #4.Complementing swaps A with T and C with G, so the counts swap too
    original_counts = count_bases(sequence)
    result_counts = count_bases(result)
    assert result_counts["A"] == original_counts["T"]
    assert result_counts["C"] == original_counts["G"]

#invalid base
def test_reverse_complement_rejects_n():
    try:
        reverse_complement("ATGN")
        assert False,"Expected ValueError"
    except ValueError as error:
        #print(str(error))
        assert "Invalid nucleotide: N" in str(error)

#TESTS FOR GC CLASSIFICATION

def test_classify_gc_levels():
    assert classify_gc_content(25.0) == "Low GC content"
    assert classify_gc_content(50.0) == "Moderate GC content"
    assert classify_gc_content(75.0) == "High GC content"

def test_classify_gc_boundaries():
    assert classify_gc_content(40.0) == "Moderate GC content"
    assert classify_gc_content(60.0) == "Moderate GC content"
    assert classify_gc_content(39.99) == "Low GC content"
    assert classify_gc_content(60.01) == "High GC content"

def test_classify_gc_rejects_out_of_range():
    try:
        classify_gc_content(101)
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "GC percentage must be between 0 and 100" in str(error)
        assert "got 101" in str(error)

def test_classify_gc_genome():
    header,sequence = read_fasta(GENOME)
    result = classify_gc_content(calculate_gc_content(sequence))
    assert result == "Moderate GC content"

def test_classify_gc_rejects_negative():
    try:
        classify_gc_content(-1)
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "got -1" in str(error)

#TESTS FOR ANALYSING THE SEQUENCE

#a tiny sequence you can check by hand
def test_analyse_small_sequence():
    result = analyse_sequence("AACG")
    assert result["length"] == 4
    assert result["base_counts"] == {"A":2,"G":1,"C":1,"T":0}
    assert result["base_percentages"]["A"] == 50
    assert result["gc_content"] == 50
    assert result["at_content"] == 50
    assert result["gc_class"] == "Moderate GC content"

#an extreme case
def test_analyse_all_gc():
    result = analyse_sequence("GGCC")
    assert result["gc_content"] == 100
    assert result["at_content"] == 0
    assert result["gc_class"] == "High GC content"

#the real genome
def test_analyse_genome():
    header,sequence = read_fasta(GENOME)
    result = analyse_sequence(sequence)
    assert result["length"] == 16570
    assert round(result["gc_content"], 2) == 44.41
    assert result["gc_class"] == "Moderate GC content"

#consistency tests on the genome
#these test properties must always hold:
def test_analyse_genome_consistency():
    header,sequence = read_fasta(GENOME)
    result = analyse_sequence(sequence)
    assert round(result["gc_content"] + result["at_content"], 6) == 100
    assert round(sum(result["base_percentages"].values()), 6) == 100
    assert sum(result["base_counts"].values()) == result["length"]

#the empty sequence
def test_analyse_empty_raises():
    try:
        analyse_sequence("")
        assert False, "Expected ValueError"
    except ValueError as error:
        assert "Cannot calculate GC content of an empty sequence" in str(error)

#TESTS FOR GENERATE REPORT

#A tiny sequence you can check by hand.
def test_report_small_sequence():
    results = analyse_sequence("AACG")
    report = generate_report("test header",results)
    
    assert "Header : test header" in report
    assert "Length : 4 bp" in report
    assert " A : 2 (50.00%)" in report
    assert " T : 0 (0.00%)" in report
    assert "GC content : 50.00%" in report
    assert "AT content : 50.00%" in report
    assert "GC class   : Moderate GC content" in report

#the real genome
def test_report_genome():
    header,sequence = read_fasta(GENOME)
    report = generate_report(header,analyse_sequence(sequence))
    assert "Length : 16,570 bp" in report
    assert "GC content : 44.41%" in report
    assert "GC class   : Moderate GC content" in report

#structure checks
def test_report_structure():
    results = analyse_sequence("AACG")
    report = generate_report("test header", results)
    assert report.startswith("=" *30)
    assert report.endswith("convention.")
    assert "40% / 60%" in report
    #nothing is printed
    assert isinstance(report,str)
        




#calling tests for header and sequence

test_read_fasta_returns_header_and_sequence_length()
test_missing_header_raises_value_error()
test_missing_fasta_file_raises_file_not_found_error()
test_empty_header_raises_value_error()
test_sequence_before_header_raises_value_error()
test_multiple_records_raise_value_error()
test_empty_sequence_raises_value_error()

#calling test for count bases

test_count_bases_small()
test_count_bases_empty()
test_count_bases_genome()

#calling tests for gc content 
test_gc_all_gc()
test_gc_half()
test_gc_no_gc()
test_gc_genome()
test_gc_empty_raises()

#calling test for validate sequence
test_validate_valid_sequence()
test_validate_rejects_n()
test_validate_rejects_x()
test_validate_rejects_lowercase()
test_validate_rejects_empty()

#calling tests for reverse complement
test_reverse_complement_small()
test_reverse_complement_empty()
test_reverse_complement_twice_returns_original()
test_reverse_complement_genome()
test_reverse_complement_rejects_n()

#calling tests for gc classification
test_classify_gc_levels()
test_classify_gc_boundaries()
test_classify_gc_rejects_out_of_range()
test_classify_gc_genome()
test_classify_gc_rejects_negative()

#calling tests for analyse sequence
test_analyse_small_sequence()
test_analyse_genome_consistency()
test_analyse_all_gc()
test_analyse_genome()
test_analyse_empty_raises()

#calling tests for generate report
test_report_small_sequence()
test_report_genome()
test_report_structure()

print("All tests passed.")

