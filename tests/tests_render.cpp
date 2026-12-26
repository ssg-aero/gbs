// The tests of gbs-render: built only with the rendering module (GBS_USE_RENDER).
#include <doctest_gtest.hpp>
#include <gbs-brep/brep>
#include <gbs-io/step/reader.h>
#include <gbs-render/vtkMeshRender.h>

#include <string>

using namespace gbs;
using namespace gbs::brep;

namespace
{
    using T = double;
}

TEST(tests_brep_mesh, vtk)
{
    // the polydata of a mesh: three points per triangle, the normals of the corners
    Model<T> m;
    const auto root = unwrap(step::read_step_file(m, std::string(GBS_TESTS_IN_DIR) + "/step/sphere.stp")).root;
    const auto mesh = unwrap(brep::mesh(m, root, MeshOptions<T>{.deflection = 1e-2}));
    const auto poly = make_polydata(mesh);
    ASSERT_EQ(poly->GetNumberOfCells(), static_cast<vtkIdType>(mesh.triangles.size()));
    ASSERT_EQ(poly->GetNumberOfPoints(), static_cast<vtkIdType>(3 * mesh.triangles.size()));
    auto *normals = poly->GetPointData()->GetNormals();
    ASSERT_NE(normals, nullptr);
    for (vtkIdType i = 0; i < poly->GetNumberOfPoints(); ++i)
    {
        double p[3], n[3];
        poly->GetPoint(i, p);
        normals->GetTuple(i, n);
        // (the sphere R 3 at the origin: the normal is the point over 3, at the poles too)
        INFO(i << " p " << p[0] << " " << p[1] << " " << p[2] << " n " << n[0] << " " << n[1] << " " << n[2]);
        for (int c = 0; c < 3; ++c)
            ASSERT_NEAR(n[c], p[c] / norm(point<T, 3>{p[0], p[1], p[2]}), 1e-2);
    }
    ASSERT_NE(make_actor(mesh, {0.2, 0.6, 0.8})->GetMapper(), nullptr);
}
