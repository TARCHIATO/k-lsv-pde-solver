#include "klsv/CraigSneydSolver.hpp"
#include "klsv/utils/AnalyticLiquiditySurfaces.hpp"
#include "klsv/utils/BlackScholes.hpp"
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    const auto oracle = klsv::utils::black_scholes_call(100.0, 100.0, 1.0, 0.03, 0.2);
    const klsv::utils::ZeroLiquiditySurface surface;
    constexpr std::array grids{
        std::array{60U, 30U, 30U}, std::array{100U, 40U, 50U},
        std::array{140U, 60U, 80U}, std::array{200U, 100U, 100U}};
    std::cout << "spot_nodes,variance_nodes,time_steps,price,oracle_price,relative_error,abs_delta_error,abs_gamma_error,kernel_ms,aligned_allocations\n"
              << std::setprecision(17);
    for (const auto& grid : grids) {
        klsv::KLSVParams params{
            .financial = {.spot = 100.0, .strike = 100.0, .maturity = 1.0, .rate = 0.03},
            .variance = {.initial_variance = 0.04, .mean_reversion = 2.0,
                         .long_run_variance = 0.04, .vol_of_vol = 0.0, .correlation = 0.0},
            .liquidity = {.sigma0 = 1.0, .epsilon = 1.0, .half_width = 5.0,
                          .sigma_min = 0.25, .sigma_max = 3.0},
            .grid = {.s_nodes = grid[0], .v_nodes = grid[1], .time_steps = grid[2]}};
        klsv::CraigSneydSolver solver(params);
        solver.prepare(surface);
        const auto result = solver.solve_backward();
        const auto& estimate = result.point_estimate;
        std::cout << grid[0] << ',' << grid[1] << ',' << grid[2] << ','
                  << estimate.price << ',' << oracle.price << ','
                  << std::abs(estimate.price - oracle.price) / oracle.price << ','
                  << std::abs(estimate.delta - oracle.delta) << ','
                  << std::abs(estimate.gamma - oracle.gamma) << ','
                  << result.diagnostics.execution_time_ms << ','
                  << result.diagnostics.aligned_allocations_in_time_loop << '\n';
    }
}
