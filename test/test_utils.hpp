#pragma once

#include <opendf/ladder_df.hpp>

namespace opendf_test {

/// Parameters for a quiet run.
inline opendf::df_parameters quiet()
{
    opendf::df_parameters p;
    p.verbose = false;
    p.diff_stream = "";
    return p;
}

/// An input with zero vertex on n = -nf ... nf-1, |m| < nb.
inline opendf::df_input empty_input(double beta, int nf, int nb)
{
    opendf::df_input in;
    in.fgrid = opendf::matsubara_grid(true, beta, -nf, 2 * nf);
    in.bgrid = opendf::matsubara_grid(false, beta, -nb + 1, 2 * nb - 1);
    in.gw = opendf::gw_type::Zero(2 * nf);
    in.delta = opendf::gw_type::Zero(2 * nf);
    in.density_vertex.assign(in.bgrid.size, opendf::matrix_type::Zero(2 * nf, 2 * nf));
    in.magnetic_vertex = in.density_vertex;
    return in;
}

} // namespace opendf_test
