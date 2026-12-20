// Baseline: triangle mesh -> OpenVDB narrow-band level set -> NanoVDB, scored at given points.
// usage: nvdb_baseline mesh.bin points.bin outprefix voxel halfwidth
// mesh.bin: i64 nv, i64 nt, f64 verts, i32 tris.  points.bin: i64 n, f64 xyz.   Prints one JSON line per encoding; writes <prefix>.<enc>.nvdb and <prefix>.<enc>.val (f32 phi, f32 grad xyz)
#include <openvdb/openvdb.h>
#include <openvdb/tools/MeshToVolume.h>
#include <nanovdb/NanoVDB.h>
#include <nanovdb/tools/CreateNanoGrid.h>
#include <nanovdb/math/SampleFromVoxels.h>
#include <nanovdb/io/IO.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <tbb/parallel_for.h>
using Clock = std::chrono::steady_clock; static double ms(Clock::time_point a) { return std::chrono::duration<double, std::milli>(Clock::now() - a).count(); }
template <class T> static std::vector<T> rd(std::ifstream& f, size_t n) { std::vector<T> v(n); f.read((char*)v.data(), n * sizeof(T)); return v; }
template <class B> static void run(const openvdb::FloatGrid& g, const char* tag, const std::string& pre, const std::vector<double>& P, double conv, float tol) {
  auto t = Clock::now(); nanovdb::GridHandle<> h;
  if constexpr (std::is_same_v<B, nanovdb::FpN>) h = nanovdb::tools::createNanoGrid<openvdb::FloatGrid, B>(g, nanovdb::tools::StatsMode::Disable, nanovdb::CheckMode::Disable, false, 0, nanovdb::tools::AbsDiff(tol));
  else h = nanovdb::tools::createNanoGrid<openvdb::FloatGrid, B>(g, nanovdb::tools::StatsMode::Disable, nanovdb::CheckMode::Disable);
  double tn = ms(t); std::string fn = pre + "." + tag + ".nvdb"; nanovdb::io::writeGrid(fn, h, nanovdb::io::Codec::NONE); const auto* gr = h.template grid<B>(); size_t n = P.size() / 3; std::vector<float> out(4 * n); t = Clock::now();
  tbb::parallel_for(tbb::blocked_range<size_t>(0, n), [&](const tbb::blocked_range<size_t>& r) { auto acc = gr->getAccessor(); auto s = nanovdb::math::createSampler<1>(acc); for (size_t i = r.begin(); i < r.end(); i++) { auto p = gr->worldToIndexF(nanovdb::Vec3f(P[3 * i], P[3 * i + 1], P[3 * i + 2])); out[4 * i] = s(p); auto d = s.gradient(p); for (int k = 0; k < 3; k++) out[4 * i + 1 + k] = d[k]; } });
  double q = ms(t); std::ofstream(pre + "." + tag + ".val", std::ios::binary).write((char*)out.data(), out.size() * 4);
  std::cout << "{\"enc\":\"" << tag << "\",\"bytes\":" << h.bufferSize() << ",\"file\":\"" << fn << "\",\"mesh_to_vdb_ms\":" << conv << ",\"to_nano_ms\":" << tn << ",\"leaves\":" << g.tree().leafCount() << ",\"active\":" << g.activeVoxelCount() << ",\"query_mps\":" << n / q / 1000 << "}" << std::endl;
}
int main(int c, char** v) {
  openvdb::initialize(); std::ifstream m(v[1], std::ios::binary), p(v[2], std::ios::binary); int64_t nv, nt, n; m.read((char*)&nv, 8); m.read((char*)&nt, 8); auto V = rd<double>(m, 3 * nv); auto T = rd<int>(m, 3 * nt); p.read((char*)&n, 8); auto P = rd<double>(p, 3 * n); double vs = atof(v[4]); float hw = atof(v[5]);
  auto t = Clock::now(); auto X = openvdb::math::Transform::createLinearTransform(vs); std::vector<openvdb::Vec3s> pts(nv); std::vector<openvdb::Vec3I> tri(nt); for (int64_t i = 0; i < nv; i++) pts[i] = openvdb::Vec3s(V[3 * i], V[3 * i + 1], V[3 * i + 2]); for (int64_t i = 0; i < nt; i++) tri[i] = openvdb::Vec3I(T[3 * i], T[3 * i + 1], T[3 * i + 2]);
  auto g = openvdb::tools::meshToLevelSet<openvdb::FloatGrid>(*X, pts, tri, std::vector<openvdb::Vec4I>(), hw); g->setGridClass(openvdb::GRID_LEVEL_SET); double conv = ms(t); float tol = c > 6 ? atof(v[6]) : vs * 0.03f;
  run<float>(*g, "f32", v[3], P, conv, tol); run<nanovdb::Fp16>(*g, "fp16", v[3], P, conv, tol); run<nanovdb::Fp8>(*g, "fp8", v[3], P, conv, tol); run<nanovdb::Fp4>(*g, "fp4", v[3], P, conv, tol); run<nanovdb::FpN>(*g, "fpn", v[3], P, conv, tol);
}
