/**
 * Parallel VLSI Wire Routing via MPI
 * Pranav Ram (pram), Varun Bhat (vbhat2)
 */

#include "wireroute.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <array> 

#include <mpi.h>
#include <queue>
#include <unistd.h>

void print_stats(const std::vector<std::vector<int>> &occupancy)
{
  int max_occupancy = 0;
  long long total_cost = 0;

  for (const auto &row : occupancy)
  {
    for (const int count : row)
    {
      max_occupancy = std::max(max_occupancy, count);
      total_cost += count * count;
    }
  }

  std::cout << "Max occupancy: " << max_occupancy << '\n';
  std::cout << "Total cost: " << total_cost << '\n';
}

inline int num_routes(const Wire &w)
{
  int dx = std::abs(w.end_x - w.start_x);
  int dy = std::abs(w.end_y - w.start_y);
  if (dx == 0 || dy == 0)
    return 1;
  return dx + dy + 2 * (dx - 1) * (dy - 1);
}

long long wire_score(const Wire &w) {
    int dx = std::abs(w.end_x - w.start_x);
    int dy = std::abs(w.end_y - w.start_y);

    return (long long)num_routes(w) * (dx + dy + 1 + 800);
}

std::vector<int> find_heavy(const std::vector<Wire> &wires, int nproc)
{
  long long total = 0;
  for (const Wire &w : wires)
    if (num_routes(w) > 1)
      total += wire_score(w);
  std::vector<int> heavy(wires.size(), 1);
  for (int w = 0; w < (int)wires.size(); w++)
    if (num_routes(wires[w]) > 1)
      heavy[w] = std::max(1LL, (wire_score(wires[w]) * nproc + total - 1) / total);
  return heavy;
}

// returns this rank's (wire, piece) list with batch_size entries per round, padded
// with wire -1. all pieces of a wire land in the same round
std::vector<std::pair<int, int>> assign_wires(const std::vector<Wire>& wires,
                              int pid, int nproc, const std::vector<int> &heavy,
                              int batch_size) {
    std::vector<std::pair<long long, int>> order;

    for (int w = 0; w < (int)wires.size(); w++) {
        long long score = wire_score(wires[w]) / heavy[w];

        if (num_routes(wires[w]) > 1)
            order.push_back({score, w});
    }

    std::sort(order.rbegin(), order.rend());

    using longas = std::pair<long long, int>;
    std::vector<std::pair<int, int>> mine;

    size_t i = 0;
    while (i < order.size()) {
        std::priority_queue<longas, std::vector<longas>, std::greater<longas>> pq;
        std::vector<int> taken(nproc, 0);
        std::vector<std::pair<int, int>> round;
        int room = nproc * batch_size;

        for (int p = 0; p < nproc; p++)
            pq.push({0, p});

        for (; i < order.size() && heavy[order[i].second] <= room; i++) {
            auto [score, w] = order[i];
            room -= heavy[w];

            for (int piece = 0; piece < heavy[w]; piece++) {
                auto [load, rank] = pq.top();
                pq.pop();

                if (rank == pid)
                    round.push_back({w, piece});

                if (++taken[rank] < batch_size)
                    pq.push({load + score, rank});
            }
        }

        round.resize(batch_size, {-1, 0});
        mine.insert(mine.end(), round.begin(), round.end());
    }

    return mine;
}
void make_route(const Wire &w, int idx, Point *pts, int &n)
{
  int start_x = w.start_x;
  int start_y = w.start_y;
  int end_x = w.end_x;
  int end_y = w.end_y;
  int dx = std::abs(end_x - start_x), dy = std::abs(end_y - start_y);
  int dirx = (end_x >= start_x) ? 1 : -1;
  int diry = (end_y >= start_y) ? 1 : -1;

  if (dx == 0 || dy == 0)
  { // if horizontal or vertical
    pts[0] = {start_x, start_y};
    pts[1] = {end_x, end_y};
    n = 2; // start + end
    return;
  }
  if (idx < dx)
  {
    int x = start_x + (idx + 1) * dirx;
    pts[0] = {start_x, start_y};
    pts[1] = {x, start_y};   // keep y, go towards end_x (intermediate val)
    pts[2] = {x, end_y};     // go to end_y with intermediate x
    pts[3] = {end_x, end_y}; // final pos
    n = 4;
  }
  else if (idx < dx + dy)
  {
    int y = start_y + (idx - dx + 1) * diry;
    pts[0] = {start_x, start_y};
    pts[1] = {start_x, y};   // keep x, go towards end_y (intermediate val)
    pts[2] = {end_x, y};     // go to end_x with intermediate y
    pts[3] = {end_x, end_y}; // final pos
    n = 4;
  }
  else
  {
    /*
      This is for 3-bend routing
      check dx + dy is the start of the 3-bend routing in our current scheme
    */
    int k = idx - (dx + dy);
    int vertical_first = k & 1;
    int cell = k >> 1;
    int offset_x = cell % (dx - 1) + 1;
    int offset_y = cell / (dx - 1) + 1;
    int xp = start_x + offset_x * dirx;
    int yp = start_y + offset_y * diry;
    pts[0] = {start_x, start_y};
    pts[2] = {xp, yp};
    pts[4] = {end_x, end_y};
    if (vertical_first)
    {
      pts[1] = {start_x, yp};
      pts[3] = {xp, end_y};
    }
    else
    {
      pts[1] = {xp, start_y};
      pts[3] = {end_x, yp};
    }
    n = 5;
  }
}
// std::vector<std::vector<int>> &occupancy

const int TILE_SIZE = 16;

bool cell_kept(const char *keep, int tiles_x, int x, int y)
{
  if (keep == nullptr)
    return true;
  return keep[(y / TILE_SIZE) * tiles_x + (x / TILE_SIZE)] != 0;
}

// mark every single tile the wire's bounding box intersects
void mark_box_tiles(std::vector<char> &keep, int tiles_x, const Wire &w)
{
  for (int ty = std::min(w.start_y, w.end_y) / TILE_SIZE; ty <= std::max(w.start_y, w.end_y) / TILE_SIZE; ty++)
    for (int tx = std::min(w.start_x, w.end_x) / TILE_SIZE; tx <= std::max(w.start_x, w.end_x) / TILE_SIZE; tx++)
      keep[ty * tiles_x + tx] = 1;
}

// return true if rank saves any of the touched tiles: 
bool box_touches_kept(const std::vector<char> &keep, int tiles_x, const Wire &w)
{
  for (int ty = std::min(w.start_y, w.end_y) / TILE_SIZE; ty <= std::max(w.start_y, w.end_y) / TILE_SIZE; ty++)
    for (int tx = std::min(w.start_x, w.end_x) / TILE_SIZE; tx <= std::max(w.start_x, w.end_x) / TILE_SIZE; tx++)
      if (keep[ty * tiles_x + tx])
        return true;
  return false;
}

void update_route(int *occ, int *occ_t, int dim_x, int dim_y, const Point *pts,
                  int n, int delta, const char *keep = nullptr)
{
  int tiles_x = (dim_x + TILE_SIZE - 1) / TILE_SIZE;
  for (int s = 0; s < n - 1; s++)
  {
    int x = pts[s].x;
    int y = pts[s].y;
    int x_next = pts[s + 1].x;
    int y_next = pts[s + 1].y;
    int x_step = (x_next > x) ? 1 : (x_next < x) ? -1
                                                 : 0;
    int y_step = (y_next > y) ? 1 : (y_next < y) ? -1
                                                 : 0;

    // every cell of this segment except its end point
    while (x != x_next || y != y_next)
    {
      if (cell_kept(keep, tiles_x, x, y))
      {
        occ[y * dim_x + x] += delta;
        occ_t[x * dim_y + y] += delta;
      }
      x += x_step;
      y += y_step;
    }
  }
  // the final endpoint
  int x_final = pts[n - 1].x;
  int y_final = pts[n - 1].y;
  if (cell_kept(keep, tiles_x, x_final, y_final))
  {
    occ[y_final * dim_x + x_final] += delta;
    occ_t[x_final * dim_y + y_final] += delta;
  }
}

int row_cost(const int *occ, int dim_x, int y, int xa, int xb)
{
  int lo = std::min(xa, xb), hi = std::max(xa, xb);
  const int *row = occ + y * dim_x;
  int cost = 0;
  for (int x = lo; x <= hi; x++)
    cost += row[x] * row[x];
  return cost;
}

int col_cost(const int *occ_t, int dim_y, int x, int ya, int yb)
{
  int lo = std::min(ya, yb), hi = std::max(ya, yb);
  const int *col = occ_t + x * dim_y;
  int cost = 0;
  for (int y = lo; y <= hi; y++)
    cost += col[y] * col[y];
  return cost;
}

int route_cost(const int *occ, const int *occ_t, int dim_x, int dim_y, const Point *pts, int n)
{
  int cost = 0;
  for (int s = 0; s < n - 1; s++)
  {
    if (pts[s].y == pts[s + 1].y)
      cost += row_cost(occ, dim_x, pts[s].y, pts[s].x, pts[s + 1].x);
    else
      cost += col_cost(occ_t, dim_y, pts[s].x, pts[s].y, pts[s + 1].y);
  }
  // interior keypoints were counted by two segments, so remove one copy
  for (int i = 1; i < n - 1; i++)
  {
    int v = occ[pts[i].y * dim_x + pts[i].x];
    cost -= v * v;
  }
  return cost;
}

/* This function write the output into 2 files
(1) It write occupancy grids into a file
(2) It convert wires from Wire to validate_wire_t by to_validate_format
(2) It write wires into another file
*/
void write_output(
    const std::vector<Wire> &wires, const int num_wires,
    const std::vector<std::vector<int>> &occupancy, const int dim_x,
    const int dim_y,
    std::string wires_output_file_path = "outputs/wire_output.txt",
    std::string occupancy_output_file_path = "outputs/occ_output.txt") {

  std::ofstream out_occupancy(occupancy_output_file_path, std::fstream::out);
  if (!out_occupancy) {
    std::cerr << "Unable to open file: " << occupancy_output_file_path << '\n';
    exit(EXIT_FAILURE);
  }
  out_occupancy << dim_x << ' ' << dim_y << '\n';

  for (const auto &row : occupancy) {
    for (size_t i = 0; i < row.size(); ++i)
      out_occupancy << row[i] << (i == row.size() - 1 ? "" : " ");
    out_occupancy << '\n';
  }
  out_occupancy.close();

  std::ofstream out_wires(wires_output_file_path, std::fstream::out);
  if (!out_wires) {
    std::cerr << "Unable to open file: " << wires_output_file_path << '\n';
    exit(EXIT_FAILURE);
  }

  out_wires << dim_x << ' ' << dim_y << '\n';
  out_wires << num_wires << '\n';

  for (const auto &wire : wires) {
    // NOTICE: we convert to keypoint representation here, using
    // to_validate_format which need to be defined in the bottom of this file
    validate_wire_t keypoints = wire.to_validate_format();
    for (int i = 0; i < keypoints.num_pts; ++i) {
      out_wires << keypoints.p[i].x << ' ' << keypoints.p[i].y;
      if (i < keypoints.num_pts - 1)
        out_wires << ' ';
    }
    out_wires << '\n';
  }

  out_wires.close();
}


int main(int argc, char *argv[]) {
  const auto init_start = std::chrono::steady_clock::now();
  int pid;
  int nproc;

  // Initialize MPI
  MPI_Init(&argc, &argv);
  // Get process rank
  MPI_Comm_rank(MPI_COMM_WORLD, &pid);
  // Get total number of processes  
  MPI_Comm_size(MPI_COMM_WORLD, &nproc);

  std::string input_filename;
  double SA_prob = 0.1;
  int SA_iters = 5;
  int batch_size = 1;

  // Read command line arguments
  int opt;
  while ((opt = getopt(argc, argv, "f:p:i:m:b:")) != -1) {
    switch (opt) {
      case 'f':
        input_filename = optarg;
        break;
      case 'p':
        SA_prob = atof(optarg);
        break;
      case 'i':
        SA_iters = atoi(optarg);
        break;
      case 'b':
        batch_size = atoi(optarg);
        break;
      default:
        if (pid == 0) {
          std::cerr << "Usage: " << argv[0] << " -f input_filename [-p SA_prob] [-i SA_iters] -b batch_size\n";
        }

        MPI_Finalize();
        exit(EXIT_FAILURE);
    }
  }

  // Check if required options are provided
  if (empty(input_filename) || SA_iters <= 0 || batch_size <= 0) {
    if (pid == 0) {
      std::cerr << "Usage: " << argv[0] << " -f input_filename [-p SA_prob] [-i SA_iters] -b batch_size\n";
    }

    MPI_Finalize();
    exit(EXIT_FAILURE);
  }

  if (pid == 0) {
    std::cout << "Number of processes: " << nproc << '\n';
    std::cout << "Simulated annealing probability parameter: " << SA_prob << '\n';
    std::cout << "Simulated annealing iterations: " << SA_iters << '\n';
    std::cout << "Input file: " << input_filename << '\n';
    std::cout << "Batch size: " << batch_size << '\n';
  }

  int dim_x = 0;
  int dim_y = 0;
  int num_wires = 0;
  std::vector<Wire> wires;
  std::vector<std::vector<int>> occupancy;
  std::vector<int> flat; // x1 y1 x2 y2 per wire, read on rank 0, then broadcast

  if (pid == 0) {
      std::ifstream fin(input_filename);

      if (!fin) {
        std::cerr << "Unable to open file: " << input_filename << ".\n";
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE); // other ranks would hang in Bcast
      }

      /* Read the grid dimension and wire information from file */
      fin >> dim_x >> dim_y >> num_wires;

      flat.resize(4 * (size_t)num_wires);
      for (auto &v : flat)
        fin >> v;
  }

  // Initial broadcast to all ranks
  int hdr[3] = {dim_x, dim_y, num_wires};
  MPI_Bcast(hdr, 3, MPI_INT, 0, MPI_COMM_WORLD);
  dim_x = hdr[0];
  dim_y = hdr[1];
  num_wires = hdr[2];
  if (pid != 0)
    flat.resize(4 * (size_t)num_wires);
  MPI_Bcast(flat.data(), 4 * num_wires, MPI_INT, 0, MPI_COMM_WORLD);

  wires.resize(num_wires);
  for (int w = 0; w < num_wires; w++) {
    wires[w].start_x = flat[4 * w];
    wires[w].start_y = flat[4 * w + 1];
    wires[w].end_x = flat[4 * w + 2];
    wires[w].end_y = flat[4 * w + 3];
  }

  /* Initialize any additional data structures needed in the algorithm */
  // every rank holds its own full copy of both grids (row-major and col-major)
  std::vector<int> occ((size_t)dim_x * dim_y, 0);
  std::vector<int> occ_t((size_t)dim_x * dim_y, 0);

  if (pid == 0) {
    const double init_time = std::chrono::duration_cast<std::chrono::duration<double>>(std::chrono::steady_clock::now() - init_start).count();
    std::cout << "Initialization time (sec): " << std::fixed << std::setprecision(10) << init_time << '\n';
  }

  MPI_Barrier(MPI_COMM_WORLD);
  const auto compute_start = std::chrono::steady_clock::now();

  // Simple OpenMP to MPI conversion
  (void)batch_size; // not used yet

  // initial route: horizontal-first one-bend route for every wire
  for (auto &wire : wires) {
    int dx = std::abs(wire.end_x - wire.start_x);
    int dy = std::abs(wire.end_y - wire.start_y);
    int idx = (dx == 0 || dy == 0) ? 0 : dx - 1;
    make_route(wire, idx, wire.pts, wire.num_pts);
  }

std::vector<int> heavy = find_heavy(wires, nproc);
std::vector<std::pair<int, int>> assigned = assign_wires(wires, pid, nproc, heavy, batch_size);

int tiles_x = (dim_x + TILE_SIZE - 1) / TILE_SIZE;
int tiles_y = (dim_y + TILE_SIZE - 1) / TILE_SIZE;
std::vector<char> keep(tiles_x * tiles_y, 0);

// markes the tiles for all the assigned wires 
for (auto [w, piece] : assigned)
  if (w >= 0)
    mark_box_tiles(keep, tiles_x, wires[w]);

// we only update the tiles that we have copied over 
std::vector<char> relevant(num_wires, 0);
for (int w = 0; w < num_wires; w++)
  relevant[w] = box_touches_kept(keep, tiles_x, wires[w]);

for (int w = 0; w < num_wires; w++)
  if (relevant[w])
    update_route(occ.data(), occ_t.data(), dim_x, dim_y,
                 wires[w].pts, wires[w].num_pts, 1, keep.data());

int local_count = assigned.size();
int max_assigned = 0;

MPI_Allreduce(&local_count, &max_assigned,
              1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

int rounds = (max_assigned + batch_size - 1) / batch_size;

    // each wire in a batch sends: 
    // which wire was updated (wire_id)
    // which route was chosen (route_id)
    // the cost of that route if the wire was split into pieces, -1 otherwise
    // how many wires to update (since we don't update all of them every round)
    int slot = 3 * batch_size + 1;
    std::vector<int> send(slot);
    std::vector<int> recv(slot * nproc);

for (int iter = 0; iter < SA_iters; iter++) {
    std::mt19937 rng(12345 + pid);
    std::uniform_real_distribution<double> dist(0.0, 1.0);

    for (int r = 0; r < rounds; r++) {
        int count = 0;
        int first = r * batch_size;
        int last = std::min(first + batch_size, (int)assigned.size());

        for (int j = first; j < last; j++) {
            auto [wire_id, piece] = assigned[j];
            if (wire_id < 0)
                continue;
            Wire &wire = wires[wire_id];

            int num = num_routes(wire);
            update_route(occ.data(), occ_t.data(), dim_x, dim_y,
                         wire.pts, wire.num_pts, -1);

            int best_idx = 0;
            int best_cost = INT_MAX;
            bool random;
            if (heavy[wire_id] > 1) {
                // every piece of this wire must make the same random choice
                std::mt19937 shared_rng(785 + iter * num_wires + wire_id);
                random = dist(shared_rng) < SA_prob;
                best_idx = shared_rng() % num;
            } else {
                random = dist(rng) < SA_prob;
                if (random)
                    best_idx = rng() % num;
            }

            if (random) {
                best_cost = 0;
            } else {
                Point candidate[MAX_PTS_PER_WIRE];
                int candidate_n;
                int lo = (long long)num * piece / heavy[wire_id];
                int hi = (long long)num * (piece + 1) / heavy[wire_id];

                for (int idx = lo; idx < hi; idx++) {
                    make_route(wire, idx, candidate, candidate_n);
                    int cost = route_cost(
                        occ.data(), occ_t.data(), dim_x, dim_y,
                        candidate, candidate_n);

                    if (cost < best_cost) {
                        best_cost = cost;
                        best_idx = idx;
                    }
                }
            }

            if (heavy[wire_id] > 1) {
                // put the old route back; the cheapest piece is applied after the Allgather
                update_route(occ.data(), occ_t.data(), dim_x, dim_y,
                             wire.pts, wire.num_pts, 1);
            } else {
                make_route(wire, best_idx, wire.pts, wire.num_pts);
                update_route(occ.data(), occ_t.data(), dim_x, dim_y,
                             wire.pts, wire.num_pts, 1);
                best_cost = -1;
            }

            send[3 * count + 1] = wire_id;
            send[3 * count + 2] = best_idx;
            send[3 * count + 3] = best_cost;
            count++;
        }
        send[0] = count;
        MPI_Allgather(
            send.data(), slot, MPI_INT,
            recv.data(), slot, MPI_INT,
            MPI_COMM_WORLD
        );

        // (wire, cost, route) of every piece, and the (wire, route) updates to apply
        std::vector<std::array<int, 3>> piece_results;
        std::vector<std::pair<int, int>> updates;
        for (int p = 0; p < nproc; p++) {
            const int *msg = recv.data() + p * slot;

            for (int k = 0; k < msg[0]; k++) {
                int wire_id = msg[3 * k + 1];
                int route_idx = msg[3 * k + 2];
                int cost = msg[3 * k + 3];
                if (cost >= 0)
                    piece_results.push_back({wire_id, cost, route_idx});
                else if (p != pid)
                    updates.push_back({wire_id, route_idx});
            }
        }

        // sorted by (wire, cost, route), so the first entry of each wire is its cheapest piece
        std::sort(piece_results.begin(), piece_results.end());
        for (size_t k = 0; k < piece_results.size(); k++)
            if (k == 0 || piece_results[k][0] != piece_results[k - 1][0])
                updates.push_back({piece_results[k][0], piece_results[k][2]});

        for (auto [wire_id, route_idx] : updates) {
            Wire &other = wires[wire_id];
            if (!relevant[wire_id]) {
                // rank 0 still needs every route for the output
                make_route(other, route_idx, other.pts, other.num_pts);
                continue;
            }
            // Remove old route
            update_route(occ.data(), occ_t.data(), dim_x, dim_y,
                         other.pts, other.num_pts, -1, keep.data());
            make_route(other, route_idx, other.pts, other.num_pts);
            update_route(occ.data(), occ_t.data(), dim_x, dim_y,
                         other.pts, other.num_pts, 1, keep.data());
        }
    }
}

  if (pid == 0) {
    const double compute_time = std::chrono::duration_cast<std::chrono::duration<double>>(std::chrono::steady_clock::now() - compute_start).count();
    std::cout << "Computation time (sec): " << std::fixed << std::setprecision(10) << compute_time << '\n';
  }

  if (pid == 0) {
    // rank 0 only kept its own tiles, we need all the tiles
    std::fill(occ.begin(), occ.end(), 0);
    std::fill(occ_t.begin(), occ_t.end(), 0);
    for (const Wire &wire : wires)
      update_route(occ.data(), occ_t.data(), dim_x, dim_y, wire.pts, wire.num_pts, 1);

    occupancy.assign(dim_y, std::vector<int>(dim_x));
    for (int y = 0; y < dim_y; y++)
      for (int x = 0; x < dim_x; x++)
        occupancy[y][x] = occ[(size_t)y * dim_x + x];

    wr_checker checker(wires, occupancy);
    checker.validate();

    /* Write wires and occupancy matrix to files */
    print_stats(occupancy);
    write_output(wires, num_wires, occupancy, dim_x, dim_y);
  }

  // Cleanup
  MPI_Finalize();
}


/* TODO (student): implement to_validate_format to convert Wire to
  validate_wire_t keypoint representation in order to run checker and
  write output
*/
validate_wire_t Wire::to_validate_format(void) const
{
  validate_wire_t w;
  w.num_pts = 0;
  for (int i = 0; i < num_pts; i++)
  {
    if (i > 0 && pts[i].x == pts[i - 1].x && pts[i].y == pts[i - 1].y)
      continue;
    w.p[w.num_pts].x = pts[i].x;
    w.p[w.num_pts].y = pts[i].y;
    w.num_pts++;
  }
  return w;
}