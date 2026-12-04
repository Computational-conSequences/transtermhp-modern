/* This file is part of TransTermHP (modified version) and is covered by the
 * GNU GPL License version 2.0. See file LICENSE.txt for more details.
 *
 * Written 2026 by Gabriel Moreno-Hagelsieb (with Claude, Anthropic).
 *
 * Minimal input stream on top of zlib. gzopen() reads gzip-compressed
 * files and also reads uncompressed files unchanged, so this class is a
 * drop-in replacement for std::ifstream for all input files.
 */

#ifndef GZSTREAM_H
#define GZSTREAM_H

#include <istream>
#include <streambuf>
#include <cstring>
#include <string>
#include <zlib.h>

class gzstreambuf : public std::streambuf
{
public:
    gzstreambuf() : _file(0)
    {
        setg(_buf + PUTBACK, _buf + PUTBACK, _buf + PUTBACK);
    }

    ~gzstreambuf() { close(); }

    bool open(const char * name)
    {
        close();
        _file = gzopen(name, "rb");
        if(_file) gzbuffer(_file, 1 << 17);
        return _file != 0;
    }

    void close()
    {
        if(_file) gzclose(_file);
        _file = 0;
    }

    bool is_open() const { return _file != 0; }

protected:
    int_type underflow()
    {
        if(gptr() < egptr()) return traits_type::to_int_type(*gptr());
        if(!_file) return traits_type::eof();

        // keep a few characters so putback() keeps working across refills
        std::streamsize keep = gptr() - eback();
        if(keep > PUTBACK) keep = PUTBACK;
        std::memmove(_buf + PUTBACK - keep, gptr() - keep, keep);

        int n = gzread(_file, _buf + PUTBACK, BUFSIZE - PUTBACK);
        if(n <= 0) return traits_type::eof();

        setg(_buf + PUTBACK - keep, _buf + PUTBACK, _buf + PUTBACK + n);
        return traits_type::to_int_type(*gptr());
    }

private:
    enum { BUFSIZE = 1 << 16, PUTBACK = 8 };
    gzFile _file;
    char _buf[BUFSIZE];

    gzstreambuf(const gzstreambuf &);
    gzstreambuf & operator=(const gzstreambuf &);
};

// input file stream that transparently handles .gz files
class igzstream : public std::istream
{
public:
    igzstream() : std::istream(0) { init(&_sb); }

    explicit igzstream(const char * name) : std::istream(0)
    {
        init(&_sb);
        open(name);
    }

    explicit igzstream(const std::string & name) : std::istream(0)
    {
        init(&_sb);
        open(name.c_str());
    }

    void open(const char * name)
    {
        if(_sb.open(name)) clear();
        else setstate(std::ios::failbit);
    }

    void close() { _sb.close(); }
    bool is_open() const { return _sb.is_open(); }

private:
    gzstreambuf _sb;
};

// remove a trailing ".gz" from a filename
inline std::string
strip_gz(const std::string & fn)
{
    if(fn.size() > 3 && fn.compare(fn.size() - 3, 3, ".gz") == 0)
        return fn.substr(0, fn.size() - 3);
    return fn;
}

#endif
