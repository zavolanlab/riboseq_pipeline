"""Write session files (.xml) for the genome browser IGV.

Used by the workflows process_data and map_to_genome. Only the standard library is needed.
"""

import os
from xml.sax.saxutils import quoteattr

ALIGNMENTS = "org.broad.igv.sam.AlignmentTrack"
COVERAGE = "org.broad.igv.sam.CoverageTrack"
SIGNAL = "org.broad.igv.track.DataSourceTrack"
FEATURES = "org.broad.igv.track.FeatureTrack"


def tag(kind, /, **attributes):
    return "<{} {}".format(kind, " ".join("{}={}".format(k, quoteattr(str(v))) for k, v in attributes.items()))


def write_session(path, genome, annotation, tracks, locus, genes=None):
    """Write an IGV session.

    genome: FASTA file with its .fai index; annotation: GTF file; tracks: list of (name, BAM or bigWig file);
    locus: region shown first; genes: GTF file with one line per gene, needed for the search by gene name if the
    annotation is compressed and indexed. All paths are written in full, so the session file itself can be moved.
    """
    genome, annotation = os.path.abspath(genome), os.path.abspath(annotation)
    tracks = [(name, os.path.abspath(file)) for name, file in tracks]
    lines = ['<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
             tag("Session", genome=genome, locus=locus, version="8") + ">",
             "    <Resources>",
             "        " + tag("Resource", path=annotation, name="Annotation", type="gtf") + "/>"]
    if genes:
        genes = os.path.abspath(genes)
        lines.append("        " + tag("Resource", path=genes, name="Genes", type="gtf") + "/>")
    lines += ["        " + tag("Resource", path=file, name=name, type="bam" if file.endswith(".bam") else "bigwig") + "/>"
              for name, file in tracks]
    lines.append("    </Resources>")
    signals = [(name, file) for name, file in tracks if not file.endswith(".bam")]
    if signals:
        lines.append("    " + tag("Panel", name="DataPanel", height=60 * len(signals) + 20) + ">")
        for name, file in signals:
            lines += ["        " + tag("Track", id=file, name=name, clazz=SIGNAL, autoScale="true", height="50",
                                       renderer="BAR_CHART", windowFunction="max", visible="true") + "/>"]
        lines.append("    </Panel>")
    alignments = [(name, file) for name, file in tracks if file.endswith(".bam")]
    for number, (name, file) in enumerate(alignments, 1):
        lines += ["    " + tag("Panel", name="Panel{}".format(number), height="75") + ">",
                  "        " + tag("Track", id=file + "_coverage", name=name + " coverage", clazz=COVERAGE, autoScale="true",
                                   height="35", visible="true") + "/>",
                  "        " + tag("Track", id=file, name=name, clazz=ALIGNMENTS, displayMode="SQUISHED", visible="true") + "/>",
                  "    </Panel>"]
    lines += ["    " + tag("Panel", name="FeaturePanel", height="120") + ">",
              "        " + tag("Track", id="Reference sequence", name="Reference sequence", clazz="org.broad.igv.track.SequenceTrack", visible="true") + "/>",
              *(["        " + tag("Track", id=genes, name="Genes", clazz=FEATURES, displayMode="COLLAPSED", visible="true") + "/>"] if genes else []),
              "        " + tag("Track", id=annotation, name="Annotation", clazz=FEATURES, displayMode="EXPANDED", visible="true") + "/>",
              "    </Panel>"]
    if alignments:  # without this, IGV gives most of the window to the first sample
        top, bottom = 0.005, 0.86 if genes else 0.9  # of the window height: end of the (empty) data panel, start of the annotation
        fractions = [top + i * (bottom - top) / len(alignments) for i in range(len(alignments) + 1)]
        lines.append("    " + tag("PanelLayout", dividerFractions=",".join("{:.4f}".format(x) for x in fractions)) + "/>")
    lines.append("</Session>")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def most_covered_transcript(counts, fai):
    """Region of the transcript with the most P sites in the CDS over all samples, as the first view of a session.

    counts: list of counts.tsv files (columns transcript, 5'UTR, CDS, 3'UTR, CDS length); fai: index of the transcripts.
    """
    total = {}
    for path in counts:
        with open(path) as handle:
            next(handle)
            for line in handle:
                transcript, _, cds = line.split("\t")[:3]
                total[transcript] = total.get(transcript, 0) + int(cds)
    with open(fai) as handle:
        lengths = dict(line.split("\t")[:2] for line in handle)
    transcript = max(total, key=lambda name: (total[name], name)) if total else next(iter(lengths))
    return "{}:1-{}".format(transcript, lengths[transcript])
