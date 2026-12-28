#include "suprem_core/str_file.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace suprem_core {
namespace {

[[noreturn]] void fail(const std::string &path, int line, const std::string &what)
{
    throw std::runtime_error(path + ":" + std::to_string(line) + ": " + what);
}

double to_double(const std::string &s, const std::string &path, int line)
{
    char *end = nullptr;
    double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end) fail(path, line, "bad number '" + s + "'");
    return v;
}

int to_int(const std::string &s, const std::string &path, int line)
{
    char *end = nullptr;
    long v = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str() || *end) fail(path, line, "bad integer '" + s + "'");
    return (int)v;
}

std::string fmt_g17(double v)
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

const char kExchangeMagic[8] = {'S', '4', 'M', 'E', 'S', 'H', '1', 0};
enum { X_DIM, X_NVRT, X_NEDG, X_POINTS, X_REGIONS, X_TRIANGLES, X_SPECIES, X_NODES, X_ORIENTATION, X_VERSION, X_TRAILER, X_COUNT };

struct Closer { void operator()(std::FILE *f) const { std::fclose(f); } };

StrFile read_exchange(std::FILE *in, const std::string &path)
{
    auto get = [&](void *to, size_t size, size_t n) {
        if (n && std::fread(to, size, n, in) != n) throw std::runtime_error(path + ": mesh hand-over cut short");
    };
    int h[X_COUNT];
    StrFile f;
    f.binary = true;
    get(h, sizeof(int), X_COUNT);
    for (int v : h) if (v < 0) throw std::runtime_error(path + ": mesh hand-over with a negative count");
    if (h[X_DIM] != 2 || h[X_NVRT] != 3 || h[X_NEDG] != 3) throw std::runtime_error(path + ": mesh hand-over is not a triangle mesh");
    f.dim = h[X_DIM]; f.nvrt = h[X_NVRT]; f.nedg = h[X_NEDG];
    f.has_model = true; f.orientation = h[X_ORIENTATION];
    get(&f.last_temperature, sizeof(double), 1);
    f.version.resize(h[X_VERSION]);
    get(&f.version[0], 1, f.version.size());
    std::vector<double> d(2 * (size_t)h[X_POINTS]);
    get(d.data(), sizeof(double), d.size());
    f.coord.reserve(h[X_POINTS]);
    for (int p = 0; p < h[X_POINTS]; ++p) f.coord.push_back({d[2 * (size_t)p], d[2 * (size_t)p + 1]});
    f.region_material.resize(h[X_REGIONS]);
    get(f.region_material.data(), sizeof(int), f.region_material.size());
    std::vector<int> t(9 * (size_t)h[X_TRIANGLES]);
    get(t.data(), sizeof(int), t.size());
    f.triangle.resize(h[X_TRIANGLES]);
    for (size_t i = 0; i < f.triangle.size(); ++i) {
        const int *v = &t[9 * i];
        StrTriangle &r = f.triangle[i];
        r.region = v[0];
        for (int k = 0; k < 3; ++k) { r.vertex[k] = v[1 + k]; r.code[k] = v[4 + k]; }
        r.father = v[7]; r.offspring = v[8];
    }
    f.species.resize(h[X_SPECIES]);
    get(f.species.data(), sizeof(int), f.species.size());
    t.resize(2 * (size_t)h[X_NODES]);
    get(t.data(), sizeof(int), t.size());
    d.resize((size_t)h[X_NODES] * h[X_SPECIES]);
    get(d.data(), sizeof(double), d.size());
    f.node.resize(h[X_NODES]);
    for (size_t i = 0; i < f.node.size(); ++i) {
        f.node[i].point = t[2 * i]; f.node[i].material = t[2 * i + 1];
        f.node[i].value.assign(d.begin() + i * h[X_SPECIES], d.begin() + (i + 1) * h[X_SPECIES]);
    }
    f.implanted.resize(h[X_SPECIES]);
    get(f.implanted.data(), sizeof(int), f.implanted.size());
    std::string text(h[X_TRAILER], 0);
    get(&text[0], 1, text.size());
    for (size_t from = 0, to; from < text.size(); from = to + 1) {
        to = text.find('\n', from);
        if (to == std::string::npos) to = text.size();
        f.trailer.push_back(text.substr(from, to - from));
    }
    return f;
}

}  // namespace

void write_exchange(const StrFile &f, const std::string &path)
{
    if (f.dim != 2 || f.nvrt != 3 || f.nedg != 3 || f.implanted.size() != f.species.size())
        throw std::runtime_error("cannot hand over this mesh in " + path);
    std::unique_ptr<std::FILE, Closer> out(std::fopen(path.c_str(), "wb"));
    if (!out) throw std::runtime_error("cannot write " + path);
    bool ok = true;
    auto put = [&](const void *from, size_t size, size_t n) { if (n && std::fwrite(from, size, n, out.get()) != n) ok = false; };
    std::string text;
    for (const std::string &l : f.trailer) { text += l; text += '\n'; }
    int h[X_COUNT];
    h[X_DIM] = f.dim; h[X_NVRT] = f.nvrt; h[X_NEDG] = f.nedg;
    h[X_POINTS] = (int)f.coord.size(); h[X_REGIONS] = (int)f.region_material.size(); h[X_TRIANGLES] = (int)f.triangle.size();
    h[X_SPECIES] = (int)f.species.size(); h[X_NODES] = (int)f.node.size(); h[X_ORIENTATION] = f.orientation;
    h[X_VERSION] = (int)f.version.size(); h[X_TRAILER] = (int)text.size();
    put(kExchangeMagic, 1, sizeof kExchangeMagic);
    put(h, sizeof(int), X_COUNT);
    put(&f.last_temperature, sizeof(double), 1);
    put(f.version.data(), 1, f.version.size());
    std::vector<double> d;
    d.reserve(2 * f.coord.size());
    for (const std::vector<double> &c : f.coord) { d.push_back(c[0]); d.push_back(c[1]); }
    put(d.data(), sizeof(double), d.size());
    put(f.region_material.data(), sizeof(int), f.region_material.size());
    std::vector<int> t;
    t.reserve(9 * f.triangle.size());
    for (const StrTriangle &r : f.triangle)
        for (int v : {r.region, r.vertex[0], r.vertex[1], r.vertex[2], r.code[0], r.code[1], r.code[2], r.father, r.offspring}) t.push_back(v);
    put(t.data(), sizeof(int), t.size());
    put(f.species.data(), sizeof(int), f.species.size());
    t.clear(); d.clear(); d.reserve(f.node.size() * f.species.size());
    for (const StrNode &n : f.node) {
        if (n.value.size() != f.species.size()) throw std::runtime_error("cannot hand over this mesh in " + path);
        t.push_back(n.point); t.push_back(n.material);
        d.insert(d.end(), n.value.begin(), n.value.end());
    }
    put(t.data(), sizeof(int), t.size());
    put(d.data(), sizeof(double), d.size());
    put(f.implanted.data(), sizeof(int), f.implanted.size());
    put(text.data(), 1, text.size());
    if (std::fclose(out.release()) || !ok) throw std::runtime_error("cannot write all of " + path + " (disk full?)");
}

StrFile read_str(const std::string &path)
{
    if (std::unique_ptr<std::FILE, Closer> raw(std::fopen(path.c_str(), "rb")); raw) {
        char magic[sizeof kExchangeMagic];
        if (std::fread(magic, 1, sizeof magic, raw.get()) == sizeof magic && !std::memcmp(magic, kExchangeMagic, sizeof magic))
            return read_exchange(raw.get(), path);
    }
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    StrFile f;
    std::string text;
    int line = 0;
    bool seen_I = false;
    while (std::getline(in, text)) {
        ++line;
        if (seen_I) { f.trailer.push_back(text); continue; }
        std::istringstream ss(text);
        std::string tag;
        if (!(ss >> tag)) continue;
        std::vector<std::string> tok;
        for (std::string t; ss >> t;) tok.push_back(t);
        if (tag == "v") {
            f.version = text.size() > 2 ? text.substr(2) : "";
        } else if (tag == "D") {
            if (tok.size() != 3) fail(path, line, "D record");
            f.dim = to_int(tok[0], path, line);
            f.nvrt = to_int(tok[1], path, line);
            f.nedg = to_int(tok[2], path, line);
        } else if (tag == "c") {
            if ((int)tok.size() != f.dim + 2) fail(path, line, "c record");
            int id = to_int(tok[0], path, line);
            if (id != (int)f.coord.size() + 1) fail(path, line, "points out of order");
            std::vector<double> c;
            for (int i = 0; i < f.dim; ++i) c.push_back(to_double(tok[1 + i], path, line));
            f.coord.push_back(c);
        } else if (tag == "r") {
            if (tok.size() != 2) fail(path, line, "r record");
            int id = to_int(tok[0], path, line);
            if (id != (int)f.region_material.size() + 1) fail(path, line, "regions out of order");
            f.region_material.push_back(to_int(tok[1], path, line));
        } else if (tag == "t") {
            if ((int)tok.size() != 2 + f.nvrt + f.nedg + 2) fail(path, line, "t record");
            StrTriangle t;
            int id = to_int(tok[0], path, line);
            if (id != (int)f.triangle.size() + 1) fail(path, line, "triangles out of order");
            t.region = to_int(tok[1], path, line);
            for (int i = 0; i < 3; ++i) t.vertex[i] = to_int(tok[2 + i], path, line);
            for (int i = 0; i < 3; ++i) t.code[i] = to_int(tok[5 + i], path, line);
            t.father = to_int(tok[8], path, line);
            t.offspring = to_int(tok[9], path, line);
            f.triangle.push_back(t);
        } else if (tag == "M") {
            if (tok.size() != 2) fail(path, line, "M record");
            f.has_model = true;
            f.orientation = to_int(tok[0], path, line);
            f.last_temperature = to_double(tok[1], path, line);
        } else if (tag == "s") {
            int n = to_int(tok.at(0), path, line);
            if ((int)tok.size() != n + 1) fail(path, line, "s record");
            for (int i = 0; i < n; ++i) f.species.push_back(to_int(tok[1 + i], path, line));
        } else if (tag == "n") {
            if (tok.size() != 2 + f.species.size()) fail(path, line, "n record");
            StrNode n;
            n.point = to_int(tok[0], path, line);
            n.material = to_int(tok[1], path, line);
            for (size_t i = 0; i < f.species.size(); ++i) n.value.push_back(to_double(tok[2 + i], path, line));
            f.node.push_back(n);
        } else if (tag == "I") {
            int n = to_int(tok.at(0), path, line);
            if ((int)tok.size() != n + 1) fail(path, line, "I record");
            for (int i = 0; i < n; ++i) f.implanted.push_back(to_int(tok[1 + i], path, line));
            seen_I = true;
        } else {
            fail(path, line, "unknown record '" + tag + "'");
        }
    }
    return f;
}

void write_str(const StrFile &f, const std::string &path)
{
    std::FILE *out = std::fopen(path.c_str(), "w");
    if (!out) throw std::runtime_error("cannot write " + path);
    std::fprintf(out, "v %s\n", f.version.c_str());
    std::fprintf(out, "D %d %d %d\n", f.dim, f.nvrt, f.nedg);
    for (size_t p = 0; p < f.coord.size(); ++p) {
        std::fprintf(out, "c %zu", p + 1);
        for (double c : f.coord[p]) std::fprintf(out, " %s", fmt_g17(c).c_str());
        std::fprintf(out, "  0\n");
    }
    for (size_t r = 0; r < f.region_material.size(); ++r)
        std::fprintf(out, "r %zu   %d\n", r + 1, f.region_material[r]);
    for (size_t t = 0; t < f.triangle.size(); ++t) {
        const StrTriangle &tr = f.triangle[t];
        std::fprintf(out, "t %zu %d ", t + 1, tr.region);
        for (int v : tr.vertex) std::fprintf(out, "%d ", v);
        for (int c : tr.code) std::fprintf(out, "%d ", c);
        std::fprintf(out, "%d %d ", tr.father, tr.offspring);
        std::fprintf(out, "\n");
    }
    if (f.has_model) std::fprintf(out, "M %d %e\n", f.orientation, f.last_temperature);
    std::fprintf(out, "s %zu  ", f.species.size());
    for (int s : f.species) std::fprintf(out, " %d", s);
    std::fprintf(out, "\n");
    for (const StrNode &n : f.node) {
        std::fprintf(out, "n %d   %d  ", n.point, n.material);
        for (double v : n.value) std::fprintf(out, " %s", fmt_g17(v).c_str());
        std::fprintf(out, "\n");
    }
    std::fprintf(out, "I %zu  ", f.implanted.size());
    for (int i : f.implanted) std::fprintf(out, " %d", i);
    std::fprintf(out, "\n");
    for (const std::string &l : f.trailer) std::fprintf(out, "%s\n", l.c_str());
    std::fclose(out);
}

}  // namespace suprem_core
