#include <array>
#include <numeric>

#include "cfd/core/cell_field.hpp"
#include "cfd/core/model.hpp"
#include "test_meshes.hpp"
#include "test_support.hpp"

using namespace cfd;

int main() {
    cfd_test::run("lookup by non-consecutive id", [] {
        Model model;
        ModelPart& fluid = model.CreateModelPart("Fluid");
        cfd_test::build_two_cell_mesh(fluid);

        CellField<double> field(fluid, -1.0);
        CHECK(field.Size() == 2);
        CHECK(field.At(205) == -1.0);
        field.At(101) = 1.5;
        field.At(205) = 2.5;
        CHECK(field.At(101) == 1.5 && field.At(205) == 2.5);
        CHECK(field.IndexOf(101) != field.IndexOf(205));
        CHECK(field.IdAt(field.IndexOf(205)) == 205);
        CHECK(field.Values()[field.IndexOf(205)] == 2.5);
        CHECK_THROWS_WITH("unknown cell id 102", field.At(102));
        CHECK_THROWS(field.At(1));  // dense index is not an ID

        CHECK_THROWS_WITH("not a root", CellField<double>(fluid.CreateSubModelPart("Sub")));
        ModelPart& open = model.CreateModelPart("Open");
        CHECK_THROWS_WITH("not frozen", CellField<double>(open));
    });

    cfd_test::run("owner/neighbour residual assembly", [] {
        Model model;
        ModelPart& fluid = model.CreateModelPart("Fluid");
        cfd_test::build_two_cell_mesh(fluid);

        // Scalar flux q.n with q = (3, 2): integrated outward flux per cell.
        const Vec2 q{3.0, 2.0};
        CellField<double> residual(fluid, 0.0);
        double boundary_total = 0.0;
        for (FaceId fid : fluid.FaceIds()) {
            const Face& f = fluid.GetFace(fid);
            const double flux = f.Length() * dot(q, f.Normal());
            residual.At(f.Owner()) += flux;
            if (f.Kind() == FaceKind::Internal) residual.At(*f.Neighbour()) -= flux;
            else boundary_total += flux;
        }
        // Uniform flux: zero net per closed cell; global sum equals boundary flux.
        CHECK_NEAR(residual.At(101), 0.0, 1e-14);
        CHECK_NEAR(residual.At(205), 0.0, 1e-14);
        const auto v = residual.Values();
        CHECK_NEAR(std::accumulate(v.begin(), v.end(), 0.0), boundary_total, 1e-14);

        // A flux only on the internal face appears with opposite signs.
        CellField<double> r2(fluid, 0.0);
        const Face& f = fluid.GetFace(7);
        r2.At(f.Owner()) += 4.0;
        r2.At(*f.Neighbour()) -= 4.0;
        CHECK(r2.At(101) == 4.0 && r2.At(205) == -4.0);
    });
    return cfd_test::summary("test_cell_field");
}
