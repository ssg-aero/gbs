#pragma once
// Writes small IGES files in memory for the tests of the IGES reader (gbs-io/iges/): the columns,
// sequence numbers, DE and P pointers and the Terminate section are made right, the parameters are
// given as text.

#include <array>
#include <cstdio>
#include <string>
#include <vector>

namespace iges_tests
{
    struct Ent
    {
        int type{};
        std::string params; ///< parameters after the type number, delimiters included, ending with the record delimiter
        int form{};
        unsigned transform{};             ///< DE pointer of a 124
        std::string status{"00000000"};   ///< blank, subordinate, use, hierarchy
        std::string label{};
        int subscript{};
    };

    /// A real as IGES writes it: always with a point or an exponent ("1.", "2.5", "1.E-07").
    inline std::string r(double x)
    {
        char b[40];
        std::snprintf(b, sizeof b, "%.17G", x);
        std::string s = b;
        if (s.find_first_of(".EN") == std::string::npos)
            s += '.';
        else if (const auto e = s.find('E'); e != std::string::npos && s.find('.') == std::string::npos)
            s.insert(e, ".");
        return s;
    }

    /// Parameters joined by ',' and ended by ';'.
    inline std::string params(const std::vector<std::string> &p)
    {
        std::string s;
        for (std::size_t i = 0; i < p.size(); ++i)
            s += p[i] + (i + 1 < p.size() ? "," : ";");
        return s;
    }

    /// Parameters of a 126 (K, M, PROP1..4, knots, weights, points, V0, V1, normal).
    inline std::string bspline126(int degree, const std::vector<double> &knots, const std::vector<double> &weights,
                                  const std::vector<std::array<double, 3>> &poles, double v0, double v1, bool polynomial = false, bool periodic = false)
    {
        std::vector<std::string> p{std::to_string(poles.size() - 1), std::to_string(degree), "0", "0", polynomial ? "1" : "0", periodic ? "1" : "0"};
        for (auto k : knots)
            p.push_back(r(k));
        for (auto w : weights)
            p.push_back(r(w));
        for (const auto &x : poles)
            for (auto c : x)
                p.push_back(r(c));
        for (auto v : {v0, v1, 0., 0., 1.})
            p.push_back(r(v));
        return params(p);
    }

    inline std::string field8(long v)
    {
        char b[16];
        std::snprintf(b, sizeof b, "%8ld", v);
        return b;
    }

    inline std::string seq(char section, std::size_t n)
    {
        char b[16];
        std::snprintf(b, sizeof b, "%c%7zu", section, n);
        return b;
    }

    /// Lines of `text` cut every `width` columns, padded with blanks.
    inline std::vector<std::string> chunks(const std::string &text, std::size_t width)
    {
        std::vector<std::string> r;
        for (std::size_t i = 0; i < text.size(); i += width)
        {
            auto c = text.substr(i, width);
            c.resize(width, ' ');
            r.push_back(c);
        }
        if (r.empty())
            r.push_back(std::string(width, ' '));
        return r;
    }

    /// Lines of `width` columns holding the parameters of `text` (each with its delimiter `pd` or `rd`), cut
    /// between the parameters as IGES writers do: only a Hollerith string (or a token longer than a line) goes
    /// on across a line end.
    inline std::vector<std::string> param_lines(const std::string &text, std::size_t width, char pd, char rd)
    {
        auto is_digit = [](char c) { return c >= '0' && c <= '9'; };
        std::vector<std::pair<std::string, bool>> tokens; // text, Hollerith
        for (std::size_t i = 0; i < text.size();)
        {
            std::size_t j = i;
            while (j < text.size() && text[j] == ' ')
                ++j;
            std::size_t k = j;
            while (k < text.size() && is_digit(text[k]))
                ++k;
            const bool hollerith = k > j && k < text.size() && (text[k] == 'H' || text[k] == 'h');
            std::size_t end = hollerith ? std::min(text.size(), k + 1 + std::stoul(text.substr(j, k - j))) : i;
            while (end < text.size() && text[end] != pd && text[end] != rd)
                ++end;
            end = std::min(text.size(), end + 1); // with its delimiter
            tokens.emplace_back(text.substr(i, end - i), hollerith);
            i = end;
        }
        std::vector<std::string> r{""};
        for (auto [s, hollerith] : tokens)
        {
            if (!hollerith && !r.back().empty() && r.back().size() + s.size() > width)
                r.emplace_back();
            while (r.back().size() + s.size() > width)
            {
                const auto room = width - r.back().size();
                r.back() += s.substr(0, room);
                s.erase(0, room);
                r.emplace_back();
            }
            r.back() += s;
        }
        if (r.size() > 1 && r.back().empty())
            r.pop_back();
        for (auto &l : r)
            l.resize(width, ' ');
        return r;
    }

    /// Global section with the given delimiters, units flag and name, resolution.
    inline std::string global(int units_flag = 2, const std::string &units_name = "2HMM", double resolution = 1e-6, char pd = ',', char rd = ';')
    {
        const std::string p(1, pd);
        std::string g = (pd == ',' ? std::string() : "1H" + p) + p + (rd == ';' ? std::string() : "1H" + std::string(1, rd)) + p;
        g += "7Hproduct" + p + "8Htest.igs" + p + "3Hgbs" + p + "5Htests" + p + "32" + p + "38" + p + "6" + p + "308" + p + "15" + p + "7Hproduct" + p + "1." + p +
             std::to_string(units_flag) + p + units_name + p + "1" + p + "0.1" + p + "15H20261217.120000" + p;
        char r[32];
        std::snprintf(r, sizeof r, "%.3E", resolution);
        g += r + p + "100." + p + "6Hauthor" + p + "3Hssg" + p + "11" + p + "0" + p + "15H20261217.120000" + std::string(1, rd);
        return g;
    }

    /// The whole file: Start line, Global section, entities (DE i is 2 i + 1), Terminate section. The Global and
    /// Parameter Data lines are cut between parameters (param_lines), or every 72 / 64 columns, in the middle
    /// of a number if need be, with `cut_anywhere` (a writer that does so: the reader takes the concatenation).
    inline std::string make_iges(const std::vector<Ent> &ents, const std::string &global_text = global(), char pd = ',',
                                 const std::string &start = "gbs IGES reader test", const std::string &eol = "\n", bool cut_anywhere = false)
    {
        // the delimiters of the Global section: "1Hx" first, or ',' and ';'
        const char gpd = global_text.starts_with("1H") && global_text.size() > 2 ? global_text[2] : ',';
        const char grd = global_text.empty() ? ';' : global_text.back();
        auto cut = [&](const std::string &text, std::size_t width, char d, char r) {
            return cut_anywhere ? chunks(text, width) : param_lines(text, width, d, r);
        };
        std::vector<std::string> s, g, d, p;
        for (const auto &c : chunks(start, 72))
            s.push_back(c + seq('S', s.size() + 1));
        for (const auto &c : cut(global_text, 72, gpd, grd))
            g.push_back(c + seq('G', g.size() + 1));
        for (std::size_t i = 0; i < ents.size(); ++i)
        {
            const auto &e = ents[i];
            const auto de = 2 * i + 1;
            const char rd = e.params.empty() ? ';' : e.params.back();
            const auto lines = cut(std::to_string(e.type) + pd + e.params, 64, pd, rd);
            const auto first = p.size() + 1;
            for (const auto &c : lines)
                p.push_back(c + " " + field8(long(de)).substr(1) + seq('P', p.size() + 1));
            std::string label = e.label;
            label.resize(8, ' ');
            d.push_back(field8(e.type) + field8(long(first)) + field8(0) + field8(0) + field8(0) + field8(0) + field8(e.transform) + field8(0) + e.status +
                        seq('D', d.size() + 1));
            d.push_back(field8(e.type) + field8(0) + field8(0) + field8(long(lines.size())) + field8(e.form) + std::string(8, ' ') + std::string(8, ' ') + label +
                        field8(e.subscript) + seq('D', d.size() + 1));
        }
        std::string t = seq('S', s.size()) + seq('G', g.size()) + seq('D', d.size()) + seq('P', p.size());
        t.resize(72, ' ');
        t += seq('T', 1);
        std::string out;
        for (const auto *sec : {&s, &g, &d, &p})
            for (const auto &l : *sec)
                out += l + eol;
        out += t + eol;
        return out;
    }
} // namespace iges_tests
