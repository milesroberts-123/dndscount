"""Calculate dN/dS using the Nei-Gojobori (1986) method."""

import click
import numpy as np
from Bio import SeqIO
from Bio.Seq import MutableSeq

ALPHABET = ["A", "T", "G", "C"]


def nonsynonymousSites(codon):
    """Return expected number of nonsynonymous sites in a codon."""
    codon = MutableSeq(codon)
    mutatedCodons = []
    for pos in range(3):
        alternatives = [x for x in ALPHABET if x != codon[pos]]
        mutatedCodon = codon[:]
        for letter in alternatives:
            mutatedCodon[pos] = letter
            mutatedCodons.append(mutatedCodon[:])
    n = 0
    for mutatedCodon in mutatedCodons:
        if mutatedCodon.translate() != codon.translate():
            n += 1/3
    return n


def countSubs(pathway):
    """Return [Nd, Sd] for a stepwise mutational pathway."""
    aaList = [x.translate() for x in pathway]
    nd = 0
    sd = 0
    for i in range(len(aaList) - 1):
        if aaList[i] != aaList[i+1]:
            nd += 1
        else:
            sd += 1
    return [nd, sd]


def codonDistance(codon1, codon2):
    """Return [Nd, Sd] between two codons."""
    codon1 = MutableSeq(codon1)
    codon2 = MutableSeq(codon2)
    distance = 0
    nd = 0
    sd = 0
    mismatchPositions = []
    for i in range(len(codon1)):
        if codon1[i] != codon2[i]:
            distance += 1
            mismatchPositions.append(i)
    if distance == 0:
        return [nd, sd]
    if distance == 1:
        if codon1.translate() == codon2.translate():
            sd += 1
        else:
            nd += 1
        return [nd, sd]
    if distance == 2:
        pathway = []
        interCodon = codon1[:]
        pathway.append(interCodon[:])
        interCodon[mismatchPositions[0]] = codon2[mismatchPositions[0]]
        pathway.append(interCodon[:])
        interCodon[mismatchPositions[1]] = codon2[mismatchPositions[1]]
        pathway.append(interCodon[:])
        pathway1Count = countSubs(pathway)
        pathway = []
        interCodon = codon1[:]
        pathway.append(interCodon[:])
        interCodon[mismatchPositions[1]] = codon2[mismatchPositions[1]]
        pathway.append(interCodon[:])
        interCodon[mismatchPositions[0]] = codon2[mismatchPositions[0]]
        pathway.append(interCodon[:])
        pathway2Count = countSubs(pathway)
        return [(a + b)/2 for a, b in zip(pathway1Count, pathway2Count)]
    if distance == 3:
        mutPos = [[0,1,2],[0,2,1],[1,2,0],[1,0,2],[2,1,0],[2,0,1]]
        subCounts = []
        for order in mutPos:
            pathway = []
            interCodon = codon1[:]
            pathway.append(interCodon[:])
            for j in order:
                interCodon[j] = codon2[j]
                pathway.append(interCodon[:])
            subCounts.append(countSubs(pathway))
        return list(np.sum(subCounts, axis=0)/6)


def remove_gaps(seq1, seq2):
    """Remove columns where either sequence has a gap. Raise if length not a multiple of 3."""
    cleaned1 = []
    cleaned2 = []
    for a, b in zip(str(seq1), str(seq2)):
        if a != "-" and b != "-":
            cleaned1.append(a)
            cleaned2.append(b)
    if len(cleaned1) % 3 != 0:
        raise click.ClickException(
            f"After removing gaps, sequence length ({len(cleaned1)}) is not a multiple of 3."
        )
    return "".join(cleaned1), "".join(cleaned2)


def pair_analysis(records):
    """Print dN/dS for all pairs of sequences."""
    recNum = len(records)
    print("\t".join(["reference", "sample", "N", "S", "Nd", "Sd", "pN", "pS", "dN", "dS", "dNdS"]))
    for j in range(recNum - 1):
        for k in range(j+1, recNum):
            refRecord = records[j]
            samRecord = records[k]
            refSeq, samSeq = remove_gaps(refRecord.seq, samRecord.seq)
            refName = refRecord.name
            samName = samRecord.name
            codonCount = len(refSeq)/3
            Nref = []
            Nsam = []
            for i in range(int(codonCount)):
                Nref.append(nonsynonymousSites(refSeq[i*3:i*3+3]))
                Nsam.append(nonsynonymousSites(samSeq[i*3:i*3+3]))
            Nref = sum(Nref)
            Nsam = sum(Nsam)
            N = (Nref + Nsam)/2
            Sref = 3*codonCount - Nref
            Ssam = 3*codonCount - Nsam
            S = (Sref + Ssam)/2
            NdSd = []
            for i in range(int(codonCount)):
                NdSd.append(codonDistance(refSeq[i*3:i*3+3], samSeq[i*3:i*3+3]))
            NdSd = np.sum(NdSd, axis=0)
            Nd = NdSd[0]
            Sd = NdSd[1]
            pN = Nd/N
            pS = Sd/S
            dN = (-3/4)*np.log(1-(4/3)*pN)
            dS = (-3/4)*np.log(1-(4/3)*pS)
            print("\t".join([refName, samName, str(N), str(S), str(Nd), str(Sd), str(pN), str(pS), str(dN), str(dS), str(dN/dS)]))


def sing_analysis(records):
    """Print N and S for each sequence."""
    print("\t".join(["sequence", "N", "S", "L"]))
    for record in records:
        seq = record.seq
        name = record.name
        L = len(seq)
        codonCount = L/3
        N = []
        for i in range(int(codonCount)):
            N.append(nonsynonymousSites(seq[i*3:i*3+3]))
        N = sum(N)
        S = 3*codonCount - N
        print("\t".join([name, str(N), str(S), str(L)]))


@click.command()
@click.argument("fasta_file", type=click.Path(exists=True))
@click.argument("analysis_mode", type=click.Choice(["pair", "sing"]))
def main(fasta_file, analysis_mode):
    records = list(SeqIO.parse(fasta_file, "fasta"))
    if analysis_mode == "pair":
        pair_analysis(records)
    elif analysis_mode == "sing":
        sing_analysis(records)


if __name__ == "__main__":
    main()
