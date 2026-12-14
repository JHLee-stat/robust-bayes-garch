// Population M_a(theta) from one long, independently generated Gaussian GARCH path.
// Derivatives hold all observations fixed; they do NOT differentiate the simulator.
// The population mode compiles this source when regenerate_population is TRUE.
// Args: output_prefix omega alpha beta kept burn block_size seed
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

int main(int argc, char **argv) {
  if (argc != 9) return 2;
  const std::string prefix = argv[1];
  const double omega = std::stod(argv[2]), alpha = std::stod(argv[3]);
  const double beta = std::stod(argv[4]);
  const uint64_t kept = std::stoull(argv[5]), burn = std::stoull(argv[6]);
  const uint64_t block = std::stoull(argv[7]), seed = std::stoull(argv[8]);
  if (!(omega > 0 && alpha >= 0 && beta >= 0 && alpha + beta < 1) ||
      kept == 0 || block == 0 || kept % block != 0) return 3;
  std::mt19937_64 engine(seed);
  std::normal_distribution<double> normal(0, 1);
  std::ofstream means(prefix + "_blocks.csv"), trace(prefix + "_trace.csv");
  if (!means || !trace) return 4;
  means << std::setprecision(17) << "block,n";
  for (int a = 0; a < 2; ++a)
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) means << ",M" << a << "_" << i << j;
  means << ",mean_x2,mean_h,mean_z,mean_z2\n";
  trace << std::setprecision(17) << "t,xprev2,h,domega,dalpha,dbeta,z\n";
  const double gamma = .2, initial_h = omega / (1 - alpha - beta);
  double h = initial_h, xprev2 = initial_h;
  std::array<double, 3> derivative{};
  std::array<long double, 18> sum{};
  long double sum_x2 = 0, sum_h = 0, sum_z = 0, sum_z2 = 0;
  for (uint64_t t = 0; t < burn + kept; ++t) {
    const double last_h = h;
    h = omega + alpha * xprev2 + beta * last_h;
    derivative[0] = 1 + beta * derivative[0];
    derivative[1] = xprev2 + beta * derivative[1];
    derivative[2] = last_h + beta * derivative[2];
    const double z = normal(engine), x2 = h * z * z;
    if (t < 2048)
      trace << t << ',' << xprev2 << ',' << h << ',' << derivative[0] << ','
            << derivative[1] << ',' << derivative[2] << ',' << z << '\n';
    if (!std::isfinite(h) || !std::isfinite(x2) || !(h > 0)) return 5;
    if (t >= burn) {
      const double weight1 = std::pow(h, -gamma / 2), weight2 = weight1 * weight1;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          const double product = (derivative[i] / h) * (derivative[j] / h);
          sum[3*i+j] += weight1 * product;
          sum[9+3*i+j] += weight2 * product;
        }
      sum_x2 += x2; sum_h += h; sum_z += z; sum_z2 += z*z;
      const uint64_t n = t - burn + 1;
      if (n % block == 0) {
        means << n / block << ',' << n;
        for (const auto v : sum) means << ',' << static_cast<double>(v / block);
        means << ',' << static_cast<double>(sum_x2 / block)
              << ',' << static_cast<double>(sum_h / block)
              << ',' << static_cast<double>(sum_z / block)
              << ',' << static_cast<double>(sum_z2 / block) << '\n';
        sum.fill(0); sum_x2 = sum_h = sum_z = sum_z2 = 0;
      }
    }
    xprev2 = x2;
  }
  std::cout << prefix << ": kept=" << kept << ", burn=" << burn
            << ", blocks=" << kept / block << ", seed=" << seed << '\n';
  return means && trace ? 0 : 6;
}
