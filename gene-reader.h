/* This file is part of TransTerm v2.0 BETA and is covered by the GNU GPL
 * License version 2.0. See file LICENSE.txt for more details.
 *
 * Modified by Gabriel Moreno-Hagelsieb (with Claude, Anthropic) in
 * 2026: added GFF3/GTF, BED and GenBank/EMBL readers, gzip input.
 * See CHANGES.md. Modified versions are distributed under the same license.
 */

#ifndef GENE_READER_H
#define GENE_READER_H
#include <iostream>
#include <fstream>
#include <string>
#include "seq.h"
#include "gzstream.h"

using namespace std;

// abstract base class of all classes that can read annotation files
class GeneReader
{
public:
    virtual bool read_genes(Genome &) = 0;
    virtual ~GeneReader() {};
    virtual bool good() = 0;
};

// read a .coords file from TIGR CMR
class CoordsReader : public GeneReader
{
public:
    CoordsReader(const string &);
    virtual ~CoordsReader() {}
    bool read_genes(Genome &);
    bool good() { return _in.good(); }
private:
    igzstream _in;
};

// read a .ptt file from GenBank
class PTTReader : public GeneReader
{
public:
    PTTReader(const string &);
    virtual ~PTTReader() {}
    bool read_genes(Genome &);
    bool good() { return _in.good(); }
private:
    igzstream _in;
    string _id;
};

// read a GFF3 (.gff, .gff3) or GTF/GFF2 (.gtf, .gff2) file.
// Column 1 (seqid) is matched against the fasta '>' ids; only features whose
// type (column 3) is listed in gff_feature_types are used as genes.
// Features split over several lines with the same ID (GFF3) or
// gene_id/transcript_id (GTF) are merged into one region.
class GFFReader : public GeneReader
{
public:
    GFFReader(const string &, bool gtf);
    virtual ~GFFReader() {}
    bool read_genes(Genome &);
    bool good() { return _in.good(); }
private:
    igzstream _in;
    bool _gtf;
};

// read a BED file (0-based, half-open; columns chrom start end [name score strand])
class BEDReader : public GeneReader
{
public:
    BEDReader(const string &);
    virtual ~BEDReader() {}
    bool read_genes(Genome &);
    bool good() { return _in.good(); }
private:
    igzstream _in;
};

// read a GenBank (.gb, .gbk, .gbff) or EMBL (.embl) flat file. These contain
// both the sequence and the annotation, so no fasta file is needed. Each
// record becomes one chromosome named by its accession.version.
class GenBankReader : public GeneReader
{
public:
    GenBankReader(const string &, bool embl);
    virtual ~GenBankReader() {}
    bool read_genes(Genome &);
    bool good() { return _in.good(); }
private:
    igzstream _in;
    bool _embl;
    string _fn;
};

// comma-separated list of GFF feature types to treat as genes (default "CDS,tRNA,rRNA,tmRNA")
extern string gff_feature_types;

// return the correct reader class given a filename
GeneReader * gene_reader_factory(const string &);

#endif
