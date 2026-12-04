/* This file is part of TransTerm v2.0 BETA and is covered by the GNU GPL
 * License version 2.0. See file LICENSE.txt for more details.
 *
 * Modified by Gabriel Moreno-Hagelsieb (with Claude, Anthropic) in
 * 2026: added GFF3/GTF, BED and GenBank/EMBL readers, gzip input.
 * See CHANGES.md. Modified versions are distributed under the same license.
 */

#include <iostream>
#include <string>
#include <sstream>
#include <cassert>
#include <cctype>
#include <map>
#include <set>
#include <algorithm>
#include <cstring>
#include <cstdlib>
#include "gene-reader.h"
#include "util.h"

// return the right kind of annotation reader given teh extn of the filename
// if none, return 0
GeneReader *
gene_reader_factory(const string & fn)
{
    string base = strip_gz(fn);
    string::size_type dot = base.rfind('.');
    if(dot == string::npos) return 0;
    string extn = base.substr(dot+1);
    if(extn == "ptt") return new PTTReader(fn);
    if(extn == "coords" || extn == "crd") return new CoordsReader(fn);
    if(extn == "gff" || extn == "gff3") return new GFFReader(fn, false);
    if(extn == "gtf" || extn == "gff2") return new GFFReader(fn, true);
    if(extn == "bed") return new BEDReader(fn);
    if(extn == "gb" || extn == "gbk" || extn == "gbff" || extn == "genbank")
        return new GenBankReader(fn, false);
    if(extn == "embl" || extn == "emb") return new GenBankReader(fn, true);
    return 0;
}


// make a new PTTReader.
PTTReader::PTTReader(const string & fn)
    : _in(fn.c_str())
{
    string base = strip_gz(fn);
    string::size_type dotpos = base.rfind('.');
    // remove the extn
    _id = (dotpos == string::npos || dotpos == 0) ? base : base.substr(0, dotpos);

    // remove leading paths .../
    _id = _id.substr(_id.rfind('/')+1);
}


// read the genes and put them into the genome
bool
PTTReader::read_genes(Genome & g)
{
    string line;
    assert(good());

    // read the header
    getline(_in, line);
    getline(_in, line);
    getline(_in, line);

    while(getline(_in, line))
    {
        string loc, strand, pid, gene, syn, code, cog, desc, name;
        int len;

        istringstream iss(line);
        iss >> loc >> strand >> len >> pid >> gene >> syn >> code >> cog;
        getline(iss, desc);
        desc = trim_front(desc);

        if(gene != "-") name = gene;
        else if(syn != "-") name = syn;
        else if(pid != "-") name = pid;
        else name = "UNK";

        vector<string> locvec;
        split(loc, '.', locvec);
        if(locvec.size() != 3)
        {
            cerr << "Bad location format: " << loc << endl;
            exit(3);
        }

        unsigned long start, end;
        start = atol(locvec[0].c_str());
        end = atol(locvec[2].c_str());

        // make sure that the coords are given as left..right where left <= right
        if(end < start)
        {
            cerr << "WARNING: TransTerm does not handle genomes with genes that wrap around." 
                 << endl;
            continue;
        }

        if(strand == "-") 
        {
            swap(start, end);
        }
        else if(strand != "+")
        {
            cerr << "Unknown strand value: " << strand << endl;
            exit(3);
        }

        Seq * s = chrom_for_id(g, _id);
        
        if(s)
        {
            if(start > s->length || end > s->length || start < 0 || end < 0)
            {
                cerr << "Bad gene coordinates: " << start << " - " << end << endl;
                exit(3);
            }

            s->genes.push_back(
                new Region(name, s, s->dna + start - 1, s->dna + end - 1, desc));
        }
        else
        {
            cerr << "Can't find seq for id: " << _id << endl;
            exit(3);
        }
    }
    return true;
}


// make a new reader for .coords file
CoordsReader::CoordsReader(const string & fn)
    : _in(fn.c_str())
{
}


// Read the gene cords file a stream formated as:
//      gene_name   start   end chrom_id
// where if start > end the gene runs on the other strand.
// Start and end are 1-based
bool
CoordsReader::read_genes(Genome & g)
{
    assert(good());
    Seq * s;
    string line;

    while(getline(_in, line))
    {
        string name, chid;
        unsigned long startidx, endidx;

        istringstream iss(line);
        chid = "";
        iss >> name >> startidx >> endidx >> chid;

        // if there was no chid, we assume that its b/c we are missing
        // the gene names.
        if(chid == "")
        {
            istringstream iss(line);
            iss >> startidx >> endidx >> chid;
            name = "UNK";
        }

        s = chrom_for_id(g, chid);
        if(s)
        {
            if(startidx > s->length || endidx > s->length ||
               startidx <= 0 || endidx <= 0)
            {
                cerr << "Bad gene coordinates: " << startidx << " .. " 
                     << endidx << endl;
                exit(3);
            }

            s->genes.push_back(
                new Region(name, s, s->dna + startidx - 1, s->dna + endidx - 1));
        }
        else
        {
            cerr << "Unknown chromosome id: " << chid << endl;
            exit(3);
        }
    }
    return true;
}


//======================================================================
// GFF3 / GTF and BED readers
//======================================================================

string gff_feature_types = "CDS,tRNA,rRNA,tmRNA";

// split on a single char without collapsing empty fields
static void
split_keep_empty(const string & s, char sep, vector<string> & out)
{
    out.clear();
    string::size_type b = 0, e;
    while((e = s.find(sep, b)) != string::npos)
    {
        out.push_back(s.substr(b, e - b));
        b = e + 1;
    }
    out.push_back(s.substr(b));
}

static string
trim(const string & s)
{
    string::size_type b = s.find_first_not_of(" \t\r\n");
    if(b == string::npos) return "";
    string::size_type e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

// decode GFF3 %XX escapes
static string
url_decode(const string & s)
{
    string r;
    for(string::size_type i = 0; i < s.size(); ++i)
    {
        if(s[i] == '%' && i + 2 < s.size() &&
           isxdigit((unsigned char)s[i+1]) && isxdigit((unsigned char)s[i+2]))
        {
            r += (char)strtol(s.substr(i+1, 2).c_str(), 0, 16);
            i += 2;
        }
        else r += s[i];
    }
    return r;
}

// parse column 9 into key -> value
static void
parse_attributes(const string & col, bool gtf, map<string,string> & attr)
{
    attr.clear();
    vector<string> parts;
    split_keep_empty(col, ';', parts);
    for(unsigned i = 0; i < parts.size(); ++i)
    {
        string p = trim(parts[i]);
        if(p.empty()) continue;
        string key, val;
        string::size_type sep = gtf ? p.find_first_of(" \t") : p.find('=');
        if(sep == string::npos)
        {
            // tolerate GFF3-style attributes in a .gtf and vice versa
            sep = gtf ? p.find('=') : p.find_first_of(" \t");
            if(sep == string::npos) continue;
        }
        key = trim(p.substr(0, sep));
        val = trim(p.substr(sep + 1));
        if(val.size() >= 2 && val[0] == '"' && val[val.size()-1] == '"')
            val = val.substr(1, val.size() - 2);
        if(!gtf) val = url_decode(val);
        if(attr.find(key) == attr.end()) attr[key] = val;
    }
}

static string
first_attr(const map<string,string> & attr, const char * keys[])
{
    for(int i = 0; keys[i]; ++i)
    {
        map<string,string>::const_iterator it = attr.find(keys[i]);
        if(it != attr.end() && !it->second.empty())
        {
            // a GFF3 value may be a comma-separated list; keep the first
            string v = it->second;
            return v;
        }
    }
    return "";
}

// look up a chromosome, also ignoring a trailing ".version" on either side
static Seq *
find_chrom(Genome & g, const string & id)
{
    Seq * s = chrom_for_id(g, id);
    if(s) return s;
    string base = id.substr(0, id.rfind('.'));
    for(EVERY_CHROM(g, C))
    {
        const string & n = (*C)->name;
        if(n.substr(0, n.rfind('.')) == base) return *C;
    }
    return chrom_for_id(g, base);
}

// one (possibly multi-segment) annotated feature
struct PendingGene
{
    string seqid, name, desc;
    char strand;
    unsigned long left, right;
    bool touches_start, touches_end;
    int nseg;
};

// sanity-check and add the collected genes to the genome
static void
add_pending(Genome & g, vector<PendingGene> & genes, const string & what)
{
    map<string, int> skipped_wrap;
    for(unsigned i = 0; i < genes.size(); ++i)
    {
        PendingGene & pg = genes[i];
        Seq * s = find_chrom(g, pg.seqid);
        if(!s)
        {
            cerr << "Can't find a fasta sequence for " << what << " seqid: "
                 << pg.seqid << endl
                 << "(fasta files must come before annotation files on the "
                 << "command line, and the first word of the '>' line must "
                 << "match column 1)" << endl;
            exit(3);
        }

        // a feature that spans the origin of a circular chromosome is
        // written either with end > length or as segments touching both
        // ends of the sequence. TransTerm can't represent these.
        if(pg.right > s->length ||
           (pg.nseg > 1 && pg.touches_start && pg.touches_end &&
            pg.right - pg.left + 1 > s->length / 2))
        {
            skipped_wrap[pg.seqid]++;
            continue;
        }
        if(pg.left < 1 || pg.left > pg.right)
        {
            cerr << "Bad gene coordinates: " << pg.left << " - " << pg.right
                 << " (" << pg.name << ")" << endl;
            exit(3);
        }

        unsigned long start = pg.left, end = pg.right;
        if(pg.strand == '-') swap(start, end);
        s->genes.push_back(new Region(pg.name, s, s->dna + start - 1,
                                      s->dna + end - 1, pg.desc));
    }
    for(map<string,int>::iterator it = skipped_wrap.begin();
        it != skipped_wrap.end(); ++it)
    {
        cerr << "WARNING: skipped " << it->second << " feature(s) on "
             << it->first << " that wrap around the origin "
             << "(TransTerm does not handle genes that wrap around)." << endl;
    }
}

GFFReader::GFFReader(const string & fn, bool gtf)
    : _in(fn.c_str()), _gtf(gtf)
{
}

// Read a GFF3 or GTF file. Columns:
//   seqid source type start end score strand phase attributes
// coordinates are 1-based, inclusive.
bool
GFFReader::read_genes(Genome & g)
{
    assert(good());

    set<string> wanted;
    {
        vector<string> t;
        split_keep_empty(gff_feature_types, ',', t);
        for(unsigned i = 0; i < t.size(); ++i)
            if(!trim(t[i]).empty()) wanted.insert(trim(t[i]));
    }

    static const char * name_keys[] =
        {"gene", "gene_name", "Name", "locus_tag", "old_locus_tag",
         "gene_id", "transcript_id", "ID", 0};
    static const char * desc_keys[] =
        {"product", "description", "Note", "note", 0};

    vector<PendingGene> genes;
    map<string, unsigned> by_id;  // seqid \t ID -> index in genes
    map<string, int> type_counts;  // to help if nothing matched
    string line;
    unsigned long lineno = 0;

    while(getline(_in, line))
    {
        ++lineno;
        if(!line.empty() && line[line.size()-1] == '\r')
            line.erase(line.size()-1);
        if(line.empty()) continue;
        if(line.compare(0, 7, "##FASTA") == 0)
        {
            // embedded sequences (Prokka, Bakta): use the ones that were not
            // already given in a separate fasta file
            Genome embedded;
            read_seqs(_in, embedded);
            for(unsigned i = 0; i < embedded.size(); ++i)
            {
                if(find_chrom(g, embedded[i]->name)) delete embedded[i];
                else g.push_back(embedded[i]);
            }
            break;
        }
        if(line[0] == '#') continue;

        vector<string> col;
        split_keep_empty(line, '\t', col);
        if(col.size() < 8)
        {
            cerr << "WARNING: skipping malformed GFF line " << lineno
                 << " (expected 9 tab-separated columns)" << endl;
            continue;
        }

        type_counts[col[2]]++;
        if(wanted.find(col[2]) == wanted.end()) continue;

        unsigned long left = strtoul(col[3].c_str(), 0, 10);
        unsigned long right = strtoul(col[4].c_str(), 0, 10);
        if(left > right) swap(left, right);

        char strand = col[6].empty() ? '.' : col[6][0];
        if(strand != '+' && strand != '-')
        {
            cerr << "WARNING: feature on line " << lineno
                 << " has no strand ('" << col[6] << "'); assuming '+'" << endl;
            strand = '+';
        }

        map<string,string> attr;
        if(col.size() >= 9) parse_attributes(col[8], _gtf, attr);

        // key used to join segments of the same feature
        string id;
        if(_gtf)
        {
            static const char * k[] = {"transcript_id", "gene_id", 0};
            id = first_attr(attr, k);
        }
        else
        {
            static const char * k[] = {"ID", 0};
            id = first_attr(attr, k);
        }

        string name = first_attr(attr, name_keys);
        if(name.empty()) name = "UNK";
        // names are written as single tokens in the output
        replace(name.begin(), name.end(), ' ', '_');

        string key = col[0] + "\t" + col[2] + "\t" + id;
        map<string,unsigned>::iterator it =
            id.empty() ? by_id.end() : by_id.find(key);
        if(it != by_id.end())
        {
            PendingGene & pg = genes[it->second];
            pg.left = min(pg.left, left);
            pg.right = max(pg.right, right);
            pg.touches_start = pg.touches_start || left == 1;
            pg.touches_end = true;  // decided against the seq length later
            pg.nseg++;
            continue;
        }

        PendingGene pg;
        pg.seqid = col[0];
        pg.name = name;
        pg.desc = first_attr(attr, desc_keys);
        pg.strand = strand;
        pg.left = left;
        pg.right = right;
        pg.touches_start = (left == 1);
        pg.touches_end = false;
        pg.nseg = 1;
        if(!id.empty()) by_id[key] = genes.size();
        genes.push_back(pg);
    }

    if(genes.empty())
    {
        cerr << "Error: no GFF features of type(s) '" << gff_feature_types
             << "' found. Types present:";
        for(map<string,int>::iterator it = type_counts.begin();
            it != type_counts.end(); ++it)
            cerr << " " << it->first << "(" << it->second << ")";
        cerr << endl << "Use --gff-features=TYPE1,TYPE2 to choose." << endl;
        exit(3);
    }

    // touches_end was only a "has more than one segment" marker; resolve it
    // against the real chromosome length now
    for(unsigned i = 0; i < genes.size(); ++i)
    {
        PendingGene & pg = genes[i];
        if(pg.nseg > 1)
        {
            Seq * s = find_chrom(g, pg.seqid);
            pg.touches_end = s && pg.right >= s->length;
        }
    }

    add_pending(g, genes, "GFF");
    return true;
}

BEDReader::BEDReader(const string & fn)
    : _in(fn.c_str())
{
}

// BED: chrom  start(0-based)  end(exclusive)  [name  score  strand ...]
bool
BEDReader::read_genes(Genome & g)
{
    assert(good());
    vector<PendingGene> genes;
    string line;
    unsigned long lineno = 0;
    while(getline(_in, line))
    {
        ++lineno;
        if(!line.empty() && line[line.size()-1] == '\r')
            line.erase(line.size()-1);
        if(line.empty() || line[0] == '#' ||
           line.compare(0, 5, "track") == 0 ||
           line.compare(0, 7, "browser") == 0) continue;

        vector<string> col;
        split_keep_empty(line, '\t', col);
        if(col.size() < 3)
        {
            cerr << "WARNING: skipping malformed BED line " << lineno << endl;
            continue;
        }
        PendingGene pg;
        pg.seqid = col[0];
        pg.left = strtoul(col[1].c_str(), 0, 10) + 1;
        pg.right = strtoul(col[2].c_str(), 0, 10);
        pg.name = (col.size() > 3 && !col[3].empty()) ? col[3] : "UNK";
        replace(pg.name.begin(), pg.name.end(), ' ', '_');
        pg.strand = (col.size() > 5 && col[5] == "-") ? '-' : '+';
        pg.nseg = 1;
        pg.touches_start = pg.touches_end = false;
        genes.push_back(pg);
    }
    add_pending(g, genes, "BED");
    return true;
}


//======================================================================
// GenBank / EMBL flat-file reader
//======================================================================

GenBankReader::GenBankReader(const string & fn, bool embl)
    : _in(fn.c_str()), _embl(embl), _fn(fn)
{
}

// one local segment of a feature location
struct LocSeg
{
    unsigned long left, right;
    bool minus;
};

// Tiny recursive-descent parser for INSDC location strings, e.g.
//   123..456   complement(1..300)   join(1..10,20..30)
//   complement(join(<1..10,20..>30))   order(...)   12^13   AB000001.1:1..10
// Remote segments (accession:range) and between-base sites (a^b) are dropped.
class LocParser
{
public:
    LocParser(const string & s) : _s(s), _p(0), _ok(true) {}

    bool parse(vector<LocSeg> & out)
    {
        expr(false, out);
        skip_ws();
        return _ok && _p == _s.size();
    }

private:
    const string & _s;
    string::size_type _p;
    bool _ok;

    void skip_ws() { while(_p < _s.size() && isspace((unsigned char)_s[_p])) ++_p; }

    bool eat(const char * w)
    {
        skip_ws();
        size_t n = strlen(w);
        if(_s.compare(_p, n, w) == 0) { _p += n; return true; }
        return false;
    }

    unsigned long number()
    {
        skip_ws();
        if(_p < _s.size() && (_s[_p] == '<' || _s[_p] == '>')) ++_p;
        string::size_type b = _p;
        while(_p < _s.size() && isdigit((unsigned char)_s[_p])) ++_p;
        if(b == _p) { _ok = false; return 0; }
        return strtoul(_s.substr(b, _p - b).c_str(), 0, 10);
    }

    void list(bool minus, vector<LocSeg> & out)
    {
        if(!eat("(")) { _ok = false; return; }
        do { expr(minus, out); } while(_ok && eat(","));
        if(!eat(")")) _ok = false;
    }

    void expr(bool minus, vector<LocSeg> & out)
    {
        if(!_ok) return;
        if(eat("complement")) { list(!minus, out); return; }
        if(eat("join") || eat("order") || eat("bond") || eat("one-of"))
        {
            list(minus, out);
            return;
        }
        if(eat("gap"))
        {
            // gap(), gap(100), gap(unk100)
            if(!eat("(")) { _ok = false; return; }
            while(_p < _s.size() && _s[_p] != ')') ++_p;
            eat(")");
            return;
        }

        // remote reference: ACCESSION.V:range --- parse and drop
        skip_ws();
        bool remote = false;
        string::size_type colon = _s.find(':', _p);
        if(colon != string::npos)
        {
            string::size_type stop = _s.find_first_of(",()", _p);
            if(stop == string::npos || colon < stop) { remote = true; _p = colon + 1; }
        }

        unsigned long a = number();
        unsigned long b = a;
        bool site = false;
        if(eat("..")) b = number();
        else if(eat("^")) { b = number(); site = true; }
        else if(eat(".")) b = number();   // old-style single-base-of-range
        if(!_ok || remote || site) return;

        LocSeg seg;
        seg.left = min(a, b);
        seg.right = max(a, b);
        seg.minus = minus;
        out.push_back(seg);
    }
};

// remove surrounding quotes and join continuation whitespace
static string
clean_qualifier(const string & v)
{
    string s = trim(v);
    if(s.size() >= 2 && s[0] == '"' && s[s.size()-1] == '"')
        s = s.substr(1, s.size() - 2);
    // "" is an escaped quote inside a qualifier value
    string::size_type q;
    while((q = s.find("\"\"")) != string::npos) s.replace(q, 2, "\"");
    // collapse runs of whitespace introduced by line wrapping
    string r;
    bool sp = false;
    for(unsigned i = 0; i < s.size(); ++i)
    {
        if(isspace((unsigned char)s[i])) { sp = true; continue; }
        if(sp && !r.empty()) r += ' ';
        sp = false;
        r += s[i];
    }
    return r;
}

// a feature collected while reading the FEATURES table
struct RawFeature
{
    string key, location;
    map<string,string> qual;
};

static Seq *
make_seq(const string & name, const string & desc, const string & bases)
{
    Seq * s = new Seq();
    s->name = name;
    s->desc = desc;
    s->length = bases.size();
    s->dna = (char*)malloc(bases.size() + 1);
    if(!s->dna)
    {
        cerr << "Couldn't allocate enough memory for sequence." << endl;
        exit(3);
    }
    memcpy(s->dna, bases.data(), bases.size());
    s->dna[bases.size()] = 0;
    return s;
}

// Read every record of a GenBank or EMBL file. EMBL lines are rewritten to
// GenBank columns ("FT   CDS   ..." -> "     CDS   ...") so one parser serves
// both formats.
bool
GenBankReader::read_genes(Genome & g)
{
    assert(good());

    set<string> wanted;
    {
        vector<string> t;
        split_keep_empty(gff_feature_types, ',', t);
        for(unsigned i = 0; i < t.size(); ++i)
            if(!trim(t[i]).empty()) wanted.insert(trim(t[i]));
    }

    enum { HEADER, FEATURES, SEQUENCE } state = HEADER;
    string locus, accession, version, definition, embl_sv;
    string bases;
    vector<RawFeature> feats;
    map<string,int> type_counts;
    int nrecords = 0, ngenes_total = 0;
    bool in_definition = false;
    string * open_qual = 0;       // qualifier value still waiting for its "
    string line;

    while(getline(_in, line))
    {
        if(!line.empty() && line[line.size()-1] == '\r')
            line.erase(line.size()-1);

        string code = _embl ? line.substr(0, 2) : "";

        // ---- end of record ------------------------------------------------
        if(line.compare(0, 2, "//") == 0)
        {
            ++nrecords;
            string name = !version.empty() ? version :
                          !accession.empty() ? accession : locus;
            if(name.empty())
            {
                cerr << "GenBank/EMBL record " << nrecords << " in " << _fn
                     << " has no LOCUS/ACCESSION name" << endl;
                exit(3);
            }

            Seq * s = find_chrom(g, name);
            if(!s && !locus.empty() && locus != name) s = find_chrom(g, locus);
            if(!s)
            {
                if(bases.empty())
                {
                    cerr << "Error: record " << name << " in " << _fn
                         << " has no sequence (a CONTIG/WGS master or an "
                         << "annotation-only download). Download the full "
                         << "record with sequence, or give the sequence in "
                         << "a fasta file before this file." << endl;
                    exit(3);
                }
                s = make_seq(name, definition, bases);
                g.push_back(s);
            }
            else if(!bases.empty() && bases.size() != s->length)
            {
                cerr << "Error: record " << name << " in " << _fn
                     << " has length " << bases.size() << " but the fasta "
                     << "sequence with that name has length " << s->length
                     << endl;
                exit(3);
            }

            // turn the features into genes
            vector<PendingGene> genes;
            static const char * name_keys[] =
                {"gene", "locus_tag", "protein_id", "label", "standard_name", 0};
            for(unsigned i = 0; i < feats.size(); ++i)
            {
                RawFeature & f = feats[i];
                type_counts[f.key]++;
                if(wanted.find(f.key) == wanted.end()) continue;

                vector<LocSeg> segs;
                LocParser lp(f.location);
                if(!lp.parse(segs))
                {
                    cerr << "WARNING: can't parse location '" << f.location
                         << "' of a " << f.key << " in " << name
                         << "; skipping it" << endl;
                    continue;
                }
                if(segs.empty()) continue;   // only remote parts

                PendingGene pg;
                pg.seqid = s->name;
                pg.name = first_attr(f.qual, name_keys);
                if(pg.name.empty()) pg.name = "UNK";
                replace(pg.name.begin(), pg.name.end(), ' ', '_');
                {
                    static const char * k[] = {"product", "note", 0};
                    pg.desc = first_attr(f.qual, k);
                }
                unsigned nminus = 0;
                pg.left = segs[0].left;
                pg.right = segs[0].right;
                pg.touches_start = pg.touches_end = false;
                for(unsigned j = 0; j < segs.size(); ++j)
                {
                    pg.left = min(pg.left, segs[j].left);
                    pg.right = max(pg.right, segs[j].right);
                    if(segs[j].minus) ++nminus;
                    if(segs[j].left == 1) pg.touches_start = true;
                    if(segs[j].right >= s->length) pg.touches_end = true;
                }
                if(nminus != 0 && nminus != segs.size())
                {
                    cerr << "WARNING: " << f.key << " " << pg.name << " in "
                         << name << " has segments on both strands "
                         << "(trans-splicing); skipping it" << endl;
                    continue;
                }
                pg.strand = nminus ? '-' : '+';
                pg.nseg = segs.size();
                genes.push_back(pg);
            }
            ngenes_total += genes.size();
            add_pending(g, genes, "GenBank");

            // reset for the next record
            locus = accession = version = definition = embl_sv = "";
            bases.clear();
            feats.clear();
            open_qual = 0;
            in_definition = false;
            state = HEADER;
            continue;
        }

        // ---- sequence lines -------------------------------------------------
        if(state == SEQUENCE)
        {
            for(unsigned i = 0; i < line.size(); ++i)
                if(isalpha((unsigned char)line[i]))
                    bases += (char)toupper(line[i]);
            continue;
        }

        // ---- header ---------------------------------------------------------
        if(!_embl)
        {
            if(line.compare(0, 5, "LOCUS") == 0)
            {
                istringstream iss(line.substr(5));
                iss >> locus;
                in_definition = false;
                continue;
            }
            if(line.compare(0, 10, "DEFINITION") == 0)
            {
                definition = trim(line.substr(10));
                in_definition = true;
                continue;
            }
            if(in_definition && line.compare(0, 12, "            ") == 0 &&
               state == HEADER)
            {
                definition += " " + trim(line);
                continue;
            }
            in_definition = false;
            if(line.compare(0, 9, "ACCESSION") == 0)
            {
                istringstream iss(line.substr(9));
                iss >> accession;
                continue;
            }
            if(line.compare(0, 7, "VERSION") == 0)
            {
                istringstream iss(line.substr(7));
                iss >> version;
                continue;
            }
            if(line.compare(0, 8, "FEATURES") == 0) { state = FEATURES; continue; }
            if(line.compare(0, 6, "ORIGIN") == 0) { state = SEQUENCE; continue; }
            if(line.compare(0, 6, "CONTIG") == 0) { state = HEADER; continue; }
        }
        else
        {
            if(code == "ID")
            {
                // ID   X56734; SV 1; linear; mRNA; STD; PLN; 1859 BP.
                istringstream iss(line.substr(2));
                iss >> locus;
                if(!locus.empty() && locus[locus.size()-1] == ';')
                    locus.erase(locus.size()-1);
                string::size_type sv = line.find("SV ");
                if(sv != string::npos)
                {
                    istringstream s2(line.substr(sv + 3));
                    s2 >> embl_sv;
                    if(!embl_sv.empty() && embl_sv[embl_sv.size()-1] == ';')
                        embl_sv.erase(embl_sv.size()-1);
                }
                if(!embl_sv.empty()) version = locus + "." + embl_sv;
                continue;
            }
            if(code == "AC" && accession.empty())
            {
                istringstream iss(line.substr(2));
                iss >> accession;
                if(!accession.empty() && accession[accession.size()-1] == ';')
                    accession.erase(accession.size()-1);
                continue;
            }
            if(code == "SV")   // old-style sequence version line
            {
                istringstream iss(line.substr(2));
                iss >> version;
                continue;
            }
            if(code == "DE")
            {
                definition += (definition.empty() ? "" : " ") + trim(line.substr(2));
                continue;
            }
            if(code == "SQ") { state = SEQUENCE; continue; }
            if(code == "FH") { state = FEATURES; continue; }
            if(code != "FT") continue;
            // make the FT line look like a GenBank feature line
            line = "  " + line.substr(2);
            state = FEATURES;
        }

        if(state != FEATURES) continue;

        // ---- feature table ----------------------------------------------
        // GenBank columns: key starts at col 6, location/qualifiers at col 22
        if(line.size() < 6) continue;
        if(line[5] != ' ' && line.compare(0, 5, "     ") == 0)
        {
            RawFeature f;
            istringstream iss(line.substr(5));
            iss >> f.key;
            getline(iss, f.location);
            f.location = trim(f.location);
            feats.push_back(f);
            open_qual = 0;
            continue;
        }
        if(line.compare(0, 21, "                     ") != 0 || feats.empty())
        {
            // anything else ends the table (e.g. BASE COUNT)
            if(line.compare(0, 1, " ") != 0) state = HEADER;
            continue;
        }

        string body = trim(line.substr(21));
        RawFeature & f = feats.back();

        if(open_qual)
        {
            *open_qual += " " + body;
            // a value is complete once it has an even number of quotes
            if(count(open_qual->begin(), open_qual->end(), '"') % 2 == 0)
            {
                *open_qual = clean_qualifier(*open_qual);
                open_qual = 0;
            }
            continue;
        }

        if(!body.empty() && body[0] == '/')
        {
            string::size_type eq = body.find('=');
            string key = body.substr(1, eq == string::npos ? string::npos : eq - 1);
            string val = eq == string::npos ? "" : body.substr(eq + 1);
            if(f.qual.find(key) != f.qual.end())
            {
                // keep the first value but still swallow continuation lines
                static string scratch;
                scratch = val;
                if(count(val.begin(), val.end(), '"') % 2 == 1) open_qual = &scratch;
                continue;
            }
            f.qual[key] = val;
            if(count(val.begin(), val.end(), '"') % 2 == 1) open_qual = &f.qual[key];
            else f.qual[key] = clean_qualifier(val);
        }
        else if(f.qual.empty())
        {
            // location continued on the next line
            f.location += body;
        }
    }

    if(state != HEADER || !bases.empty() || !feats.empty())
    {
        cerr << "WARNING: " << _fn << " does not end with '//'; "
             << "the last record was ignored" << endl;
    }
    if(nrecords == 0)
    {
        cerr << "Error: no GenBank/EMBL records found in " << _fn << endl;
        exit(3);
    }
    if(ngenes_total == 0)
    {
        cerr << "Error: no features of type(s) '" << gff_feature_types
             << "' found in " << _fn << ". Types present:";
        for(map<string,int>::iterator it = type_counts.begin();
            it != type_counts.end(); ++it)
            cerr << " " << it->first << "(" << it->second << ")";
        cerr << endl << "Use --features=TYPE1,TYPE2 to choose." << endl;
        exit(3);
    }
    return true;
}
