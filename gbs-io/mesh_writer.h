#pragma once
/**
 * @file mesh_writer.h
 * @brief STL (ASCII and binary) and Wavefront OBJ files of a triangle mesh of the native BREP
 * (`gbs-brep/mesh.h`, stage 3, `docs/sources/design/brep_palier3_mesh.md`).
 *
 * - STL: one facet per triangle, its normal that of the triangle (the corners in the sense of
 *   the mesh, counter-clockwise seen from outside); single precision in the binary form, little
 *   endian whatever the host; the writer of `stl.h` (a triangle two corners of which are written
 *   at the same point dropped, the file written whole or not at all). `stl_zones` groups the
 *   triangles by the name of their face, for an STL file in zones.
 * - OBJ: the vertices once (`v`), the normal of each corner (`vn`, those of the surfaces), one
 *   group per face of the model (`g face<index>`); the vertices of a shared edge are shared; the
 *   file written whole or not at all.
 */
#include <gbs-brep/mesh.h>
#include <gbs-io/real_format.h>
#include <gbs-io/stl.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <string>
#include <stdexcept>
#include <string_view>

namespace gbs::io
{
    namespace mesh_writer_detail
    {
        /// Appends the three coordinates of p after the tag, each in its shortest exact form,
        /// with a point as decimal separator whatever the locale (`append_real`).
        template <std::floating_point T>
        void line(std::string &out, std::string_view tag, const point<T, 3> &p)
        {
            out += tag;
            for (T x : p)
            {
                out += ' ';
                append_real(out, double(x));
            }
            out += '\n';
        }

        /// Writes a file whole or not at all (`write_text_atomic`); `InvalidFile` when it cannot be
        /// written, or when the text cannot be made (`std::invalid_argument` of `text()`).
        template <typename F>
        auto write_file(F &&text, const std::filesystem::path &path) -> brep::BuildResult<void>
        {
            try
            {
                write_text_atomic(path, std::forward<F>(text)());
            }
            catch (const std::filesystem::filesystem_error &e)
            {
                return std::unexpected(brep::BuildError{brep::BuildErrc::InvalidFile, "cannot write " + path.string() + ": " + e.code().message(), {}});
            }
            catch (const std::invalid_argument &e) // (a vertex not finite in single precision, a name)
            {
                return std::unexpected(brep::BuildError{brep::BuildErrc::InvalidFile, "cannot write " + path.string() + ": " + e.what(), {}});
            }
            return {};
        }

        /// The STL text of a mesh (`write_stl`), the triangles dropped and the vertices merged
        /// counted where the pointers are not null (`StlWriteOptions`).
        template <std::floating_point T>
        [[nodiscard]] std::string write_stl(const brep::Mesh<T> &mesh, bool binary, std::string_view name, std::size_t *dropped, std::size_t *merged)
        {
            return stl_detail::write(std::span<const point<T, 3>>{mesh.vertices}, mesh.triangles.size(), [&](std::size_t k) { return mesh.triangles[k]; },
                                     {}, StlWriteOptions{.binary = binary, .name = name, .dropped = dropped, .merged = merged});
        }

        /// Writes the STL file of a mesh (`write_stl_file`), the counts as `write_stl` above.
        template <std::floating_point T>
        auto write_stl_file(const brep::Mesh<T> &mesh, const std::filesystem::path &path, bool binary, std::size_t *dropped, std::size_t *merged)
            -> brep::BuildResult<void>
        {
            return write_file([&] { return write_stl(mesh, binary, path.stem().string(), dropped, merged); }, path);
        }
    }

    /**
     * @brief The STL text of a mesh: binary (an 80-byte header "binary STL <name>", then 50 bytes
     * per triangle) or ASCII ("solid <name>"); a triangle two corners of which are written at the
     * same point (two vertices rounded to the same float) dropped, and its neighbour across the
     * side so squashed with it (`stl.h`).
     *
     * @throws std::invalid_argument for a vertex not finite in single precision (binary) or not
     * finite (ASCII), a name with a line end
     */
    template <std::floating_point T>
    [[nodiscard]] std::string write_stl(const brep::Mesh<T> &mesh, bool binary = true, std::string_view name = "gbs")
    {
        return mesh_writer_detail::write_stl(mesh, binary, name, nullptr, nullptr);
    }

    /**
     * @brief The triangles of a mesh of the model in zones, for an STL file: the faces of the same
     * name together, those without a name in `default_name` (empty: the name of the file, when
     * written), the zones in the order their first face comes in the mesh.
     *
     * The triangles are reordered so that each zone is contiguous; the vertices are those of the
     * mesh, unchanged, so the nodes common to two zones stay common.
     */
    template <std::floating_point T>
        requires obj_real<T>
    [[nodiscard]] auto stl_zones(const brep::Model<T> &model, const brep::Mesh<T> &mesh, std::string_view default_name) -> StlMesh<T>
    {
        StlMesh<T> out;
        out.mesh.vertices.assign(mesh.vertices.begin(), mesh.vertices.end());
        std::vector<std::string> names;
        std::vector<std::vector<const typename brep::Mesh<T>::FaceRange *>> ranges;
        for (const auto &fr : mesh.faces)
        {
            auto name = model.name(fr.face);
            if (name.empty())
                name = default_name;
            auto it = std::ranges::find(names, name);
            if (it == names.end())
            {
                names.push_back(name);
                ranges.emplace_back();
                it = names.end() - 1;
            }
            ranges[std::size_t(it - names.begin())].push_back(&fr);
        }
        for (std::size_t z = 0; z < names.size(); ++z)
        {
            StlZone zone{names[z], static_cast<std::uint32_t>(out.mesh.faces.size()), 0};
            for (const auto *fr : ranges[z])
                for (std::uint32_t k = fr->first; k < fr->first + fr->count; ++k)
                    out.mesh.faces.push_back(mesh.triangles[k]);
            zone.count = static_cast<std::uint32_t>(out.mesh.faces.size() - zone.first);
            out.zones.push_back(std::move(zone));
        }
        return out;
    }

    /// The Wavefront OBJ text of a mesh.
    template <std::floating_point T>
    [[nodiscard]] std::string write_obj(const brep::Mesh<T> &mesh)
    {
        using namespace mesh_writer_detail;
        std::string out = "# gbs mesh\n";
        for (const auto &p : mesh.vertices)
            line(out, "v", p);
        for (const auto &n : mesh.normals)
            line(out, "vn", n);
        for (const auto &fr : mesh.faces)
        {
            out += "g face" + std::to_string(fr.face.index) + "\n";
            for (std::uint32_t k = fr.first; k < fr.first + fr.count; ++k)
            {
                const auto &t = mesh.triangles[k];
                // (indices from 1; the normals of the triangle k are 3 k .. 3 k + 2)
                out += "f";
                for (std::uint32_t c = 0; c < 3; ++c)
                    out += ' ' + std::to_string(t[c] + 1) + "//" + std::to_string(3 * k + c + 1);
                out += '\n';
            }
        }
        return out;
    }

    /// Writes the STL file of a mesh (`write_stl`), whole or not at all; `InvalidFile` when it
    /// cannot be written or made.
    template <std::floating_point T>
    auto write_stl_file(const brep::Mesh<T> &mesh, const std::filesystem::path &path, bool binary = true) -> brep::BuildResult<void>
    {
        return mesh_writer_detail::write_stl_file(mesh, path, binary, nullptr, nullptr);
    }

    /// Writes the OBJ file of a mesh (`write_obj`), whole or not at all; `InvalidFile` when it
    /// cannot be written.
    template <std::floating_point T>
    auto write_obj_file(const brep::Mesh<T> &mesh, const std::filesystem::path &path) -> brep::BuildResult<void>
    {
        return mesh_writer_detail::write_file([&] { return write_obj(mesh); }, path);
    }
}
