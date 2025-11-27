#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <sstream>
#include <cctype>

using namespace std;
using Clock = std::chrono::high_resolution_clock;
using ns = std::chrono::nanoseconds;

int dbu;
int site_width_dbu;
int TIME_LIMIT_MS;

struct macro_info
{
    string class_type;
    double size_x_micron;
    double size_y_micron;
    string site;
};
struct row_info
{
    string row_name;
    string site;
    int origin_x_dbu;
    int origin_y_dbu;
    string orient;
    int x_site_size;
    int y_site_size;
    int x_spacing_dbu;
};
struct inst_info
{
    string id;
    string type;
    string mov_or_fix;
    int x_dbu;
    int y_dbu;
    string orient;
};
struct pin_map
{
    string net_name;
    int x_dbu;
    int y_dbu;
    string orient;
};
struct net_map
{
    vector<string> connected_insts;
};
struct RowStripe
{
    string row_name;
    int x_origin_dbu;
    int y_origin_dbu;
    int x_sites;
    string orient;
    int x_spacing_dbu;
    vector<pair<int, int>> row_blocks;
    vector<inst_info> placed_insts;
};
struct rect
{
    int x_left;
    int x_right;
    int y_bottom;
    int y_top;
};

vector<RowStripe> make_cell_map(vector<row_info> &row_table,
                                unordered_map<string, inst_info> &inst_table,
                                unordered_map<string, inst_info> &block_map)
{
    vector<RowStripe> row_stripes;
    row_stripes.resize(row_table.size());

    unordered_map<int, int> y2row;
    y2row.reserve(row_table.size() * 2);

    for (int i = 0; i < (int)row_table.size(); ++i)
    {
        auto &row = row_table[i];
        RowStripe rs;
        rs.row_name = row.row_name;
        rs.x_origin_dbu = row.origin_x_dbu;
        rs.y_origin_dbu = row.origin_y_dbu;
        rs.x_sites = row.x_site_size;
        rs.x_spacing_dbu = row.x_spacing_dbu;
        rs.orient = row.orient;
        rs.row_blocks.clear();
        rs.placed_insts.clear();

        row_stripes[i] = std::move(rs);
        y2row[row.origin_y_dbu] = i;
    }

    for (auto &kv : inst_table)
    {
        const inst_info &inst = kv.second;
        if (inst.mov_or_fix != "PLACED")
            continue;

        auto it = y2row.find(inst.y_dbu);
        if (it == y2row.end())
            continue;

        int ridx = it->second;
        row_stripes[ridx].placed_insts.push_back(inst);
    }

    for (auto &row : row_stripes)
    {
        std::sort(row.placed_insts.begin(), row.placed_insts.end(),
                  [](const inst_info &a, const inst_info &b)
                  { return a.x_dbu < b.x_dbu; });
    }

    return row_stripes;
}

void makey2row_idx(vector<RowStripe> &rowstripes, unordered_map<int, int> &y2row_idx)
{
    for (int i = 0; i < (int)rowstripes.size(); i++)
    {
        y2row_idx.insert({rowstripes[i].y_origin_dbu, i});
    }
}

void calculate_block_bound(unordered_map<string, inst_info> &block_map,
                           unordered_map<string, macro_info> &library,
                           vector<RowStripe> &row_stripes)
{
    for (auto &kv : block_map)
    {
        const inst_info &blk = kv.second;
        auto it = library.find(blk.type);
        if (it == library.end())
            continue;
        const auto &mac = it->second;
        int xL = blk.x_dbu;
        int xR = blk.x_dbu + (int)llround(mac.size_x_micron * dbu);
        int yB = blk.y_dbu;
        int yT = blk.y_dbu + (int)llround(mac.size_y_micron * dbu);
        for (auto &row : row_stripes)
        {
            if (row.y_origin_dbu >= yB && row.y_origin_dbu < yT)
            {
                row.row_blocks.push_back({xL, xR});
            }
        }
    }
}

static long long delta_hpwl_cached(
    const string &A, const string &B,
    unordered_map<string, inst_info> &inst_table,
    unordered_map<string, net_map> &net_table,
    unordered_map<string, vector<string>> &inst2nets,
    unordered_map<string, pin_map> &pin_table,
    unordered_map<string, long long> &net2hpwl,
    int ax, int ay, int bx, int by,
    std::vector<std::pair<std::string, long long>> *out_new = nullptr)
{
    long long delta = 0;

    static std::vector<std::string> nets;
    nets.clear();

    auto &na = inst2nets[A];
    auto &nb = inst2nets[B];
    nets.reserve(na.size() + nb.size());
    nets.insert(nets.end(), na.begin(), na.end());
    nets.insert(nets.end(), nb.begin(), nb.end());

    std::sort(nets.begin(), nets.end());
    nets.erase(std::unique(nets.begin(), nets.end()), nets.end());

    if (out_new)
        out_new->clear();

    for (const auto &netname : nets)
    {
        long long before = net2hpwl[netname];

        const auto &net = net_table[netname];
        int x_max = INT_MIN, x_min = INT_MAX;
        int y_max = INT_MIN, y_min = INT_MAX;

        for (const auto &name : net.connected_insts)
        {
            int xx, yy;
            if (name == A)
            {
                xx = ax;
                yy = ay;
            }
            else if (name == B)
            {
                xx = bx;
                yy = by;
            }
            else
            {
                auto itI = inst_table.find(name);
                if (itI != inst_table.end())
                {
                    xx = itI->second.x_dbu;
                    yy = itI->second.y_dbu;
                }
                else
                {
                    const auto &p = pin_table[name];
                    xx = p.x_dbu;
                    yy = p.y_dbu;
                }
            }
            x_max = max(x_max, xx);
            x_min = min(x_min, xx);
            y_max = max(y_max, yy);
            y_min = min(y_min, yy);
        }

        long long after = (x_max - x_min) + (y_max - y_min);
        delta += (after - before);

        if (out_new)
            out_new->emplace_back(netname, after);
    }

    return delta;
}

long long calculate_HPWL(const vector<string> &net,
                         unordered_map<string, inst_info> &inst_table,
                         unordered_map<string, pin_map> &pin_table)
{
    long long hpwl = 0;
    int min_x = INT_MAX;
    int max_x = INT_MIN;
    int min_y = INT_MAX;
    int max_y = INT_MIN;
    bool any = false;
    for (const auto &name : net)
    {
        auto itI = inst_table.find(name);
        if (itI != inst_table.end())
        {

            const inst_info &inst = itI->second;

            min_x = min(min_x, inst.x_dbu);
            max_x = max(max_x, inst.x_dbu);
            min_y = min(min_y, inst.y_dbu);
            max_y = max(max_y, inst.y_dbu);
            any = true;
        }
        else
        {
            auto itP = pin_table.find(name);
            if (itP != pin_table.end())
            {
                const pin_map &pin = itP->second;
                min_x = min(min_x, pin.x_dbu);
                max_x = max(max_x, pin.x_dbu);
                min_y = min(min_y, pin.y_dbu);
                max_y = max(max_y, pin.y_dbu);
                any = true;
            }
        }
    }
    if (!any)
        return 0;
    hpwl = (long long)(max_x - min_x) + (long long)(max_y - min_y);
    return hpwl;
}

static unordered_map<string, long long> build_net2hpwl_cache(
    unordered_map<string, net_map> &net_table,
    unordered_map<string, inst_info> &inst_table,
    unordered_map<string, pin_map> &pin_table)
{
    unordered_map<string, long long> net2hpwl;
    int count = 0;
    for (auto &kv : net_table)
    {
        net2hpwl[kv.first] = calculate_HPWL(kv.second.connected_insts, inst_table, pin_table);
        count++;
    }
    return net2hpwl;
}

unordered_map<string, vector<string>> build_inst2nets(const unordered_map<string, net_map> &net_table)
{
    unordered_map<string, vector<string>> m;
    for (auto &kv : net_table)
    {
        const string &netname = kv.first;
        for (auto &name : kv.second.connected_insts)
            m[name].push_back(netname);
    }
    return m;
}

unordered_map<string, int> build_macro_width_dbu(const unordered_map<string, macro_info> &lib)
{
    unordered_map<string, int> w;
    for (auto &kv : lib)
    {
        const auto &mac = kv.second;
        int wx = (int)llround(mac.size_x_micron * dbu);
        w[kv.first] = wx;
    }
    return w;
}

static bool bbox_excluding(const inst_info &me,
                           unordered_map<string, net_map> &net_table,
                           unordered_map<string, pin_map> &pin_table,
                           const string &net_name,
                           unordered_map<string, inst_info> &inst_table,
                           vector<int> &L, vector<int> &R, vector<int> &T, vector<int> &B)
{
    auto it = net_table.find(net_name);
    if (it == net_table.end())
        return false;
    const auto &net = it->second;
    int x_left = INT_MAX, x_right = INT_MIN, y_bottom = INT_MAX, y_top = INT_MIN;
    bool flag = false;
    for (const auto &name : net.connected_insts)
    {
        if (name == me.id)
            continue;
        auto itI = inst_table.find(name);
        if (itI != inst_table.end())
        {
            const auto &o = itI->second;
            x_left = min(x_left, o.x_dbu);
            x_right = max(x_right, o.x_dbu);
            y_bottom = min(y_bottom, o.y_dbu);
            y_top = max(y_top, o.y_dbu);
            flag = true;
            continue;
        }
        auto itP = pin_table.find(name);
        if (itP != pin_table.end())
        {
            const auto &p = itP->second;
            x_left = min(x_left, p.x_dbu);
            x_right = max(x_right, p.x_dbu);
            y_bottom = min(y_bottom, p.y_dbu);
            y_top = max(y_top, p.y_dbu);
            flag = true;
        }
    }
    if (!flag)
        return false;
    L.push_back(x_left);
    R.push_back(x_right);
    B.push_back(y_bottom);
    T.push_back(y_top);
    return true;
}

static int median_value(vector<int> &v)
{
    if (v.empty())
        return 0;
    size_t mid = v.size() / 2;
    nth_element(v.begin(), v.begin() + mid, v.end());
    return v[mid];
}

static rect cal_optimal_region(vector<int> &L, vector<int> &R, vector<int> &T, vector<int> &B)
{
    rect optimal_region;
    int iL = median_value(L);
    int iR = median_value(R);
    int iB = median_value(B);
    int iT = median_value(T);
    optimal_region.x_left = min(iL, iR);
    optimal_region.x_right = max(iL, iR);
    optimal_region.y_bottom = min(iB, iT);
    optimal_region.y_top = max(iB, iT);
    optimal_region.x_left;
    optimal_region.x_right;
    optimal_region.y_bottom;
    optimal_region.y_top;
    return optimal_region;
}

static rect compute_optimal_region_for_inst(const string &inst_name,
                                            unordered_map<string, net_map> &net_table,
                                            unordered_map<string, pin_map> &pin_table,
                                            unordered_map<string, inst_info> &inst_table,
                                            unordered_map<string, vector<string>> &inst2nets)
{
    vector<int> L, R, T, B;
    auto itc = inst_table.find(inst_name);
    const inst_info &me = itc->second;
    auto itn = inst2nets.find(inst_name);
    if (itn != inst2nets.end())
    {
        for (const auto &netname : itn->second)
        {
            bbox_excluding(me, net_table, pin_table, netname, inst_table, L, R, T, B);
        }
    }
    return cal_optimal_region(L, R, T, B);
}

static bool no_overlap_with_blocks(int L, int R, const vector<pair<int, int>> &blocks)
{
    for (const auto &b : blocks)
    {
        if (!(R <= b.first || b.second <= L))
            return false;
    }
    return true;
}

static bool inside_row_usable_range(int L, int R, int row_xL, int row_xR)
{
    return (L >= row_xL) && (R <= row_xR);
}

static bool ok_row_single_swap_with_blocks(
    const RowStripe &row,
    int idx,
    int newL, int newR, unordered_map<string, int> &width_dbu)
{
    int rowL = row.x_origin_dbu;
    int rowR = row.x_origin_dbu + row.x_sites * row.x_spacing_dbu;
    if (newL < rowL || newR > rowR)
        return false;

    for (const auto &blk : row.row_blocks)
    {
        int blkL = blk.first;
        int blkR = blk.second;
        if (!(newR <= blkL || blkR <= newL))
            return false;
    }

    const int N = (int)row.placed_insts.size();

    if (idx - 1 >= 0)
    {
        const inst_info &L = row.placed_insts[idx - 1];
        int Lw = width_dbu[L.type];
        int Ll = L.x_dbu;
        int Lr = Ll + Lw;

        if (!(newL >= Lr))
            return false;
    }

    if (idx + 1 < N)
    {
        const inst_info &R = row.placed_insts[idx + 1];
        int Rw = width_dbu[R.type];
        int Rl = R.x_dbu;
        int Rr = Rl + Rw;

        if (!(newR <= Rl))
            return false;
    }

    return true;
}

static bool check_legal_swap_same_row_fast(
    const RowStripe &row,
    int ia, int ib,
    unordered_map<string, int> &width_dbu)
{
    if (ia == ib) return false;
    if (ia > ib) std::swap(ia, ib);

    const inst_info &A = row.placed_insts[ia];
    const inst_info &B = row.placed_insts[ib];

    int wA = width_dbu[A.type];
    int wB = width_dbu[B.type];

    int newAL = B.x_dbu;
    int newAR = newAL + wA;
    int newBL = A.x_dbu;
    int newBR = newBL + wB;

    if (!ok_row_single_swap_with_blocks(row, ia, newAL, newAR, width_dbu))
        return false;
    if (!ok_row_single_swap_with_blocks(row, ib, newBL, newBR, width_dbu))
        return false;

    if (ia + 1 == ib)
    {
        if (!(newAR <= newBL || newBR <= newAL))
            return false;
    }

    return true;
}

static bool check_legal_swap_two_rows_fast(
    const RowStripe &rowA, int idxA,
    const RowStripe &rowB, int idxB,
    unordered_map<string, int> &width_dbu)
{
    const inst_info &A = rowA.placed_insts[idxA];
    const inst_info &B = rowB.placed_insts[idxB];

    int wA, wB;
    auto itWA = width_dbu.find(A.type);
    auto itWB = width_dbu.find(B.type);
    if (itWA == width_dbu.end() || itWB == width_dbu.end())
        return false;
    wA = itWA->second;
    wB = itWB->second;

    int newBL = A.x_dbu;
    int newBR = newBL + wB;

    int newAL = B.x_dbu;
    int newAR = newAL + wA;

    if (!ok_row_single_swap_with_blocks(rowA, idxA, newBL, newBR, width_dbu))
        return false;

    if (!ok_row_single_swap_with_blocks(rowB, idxB, newAL, newAR, width_dbu))
        return false;

    return true;
}

static bool global_swap_one_pass(vector<RowStripe> &rowstripes,
                                 unordered_map<string, inst_info> &inst_table,
                                 unordered_map<string, net_map> &net_table,
                                 unordered_map<string, vector<string>> &inst2nets,
                                 unordered_map<string, pin_map> &pin_table,
                                 unordered_map<string, int> &width_dbu,
                                 int max_row_delta,
                                 long long &total_hpwl,
                                 unordered_map<string, long long> &net2hpwl,
                                 int K,
                                 int x_w,
                                 unordered_map<int, int> &y2row_idx)
{
    bool any_improved = false;
    const int ROWS = (int)rowstripes.size();

    const int MAX_ROW_DELTA = max_row_delta;
    const int K_NEAR = K;
    int X_WIN;

    int total_insts = (int)inst_table.size();
    int stride = 1;

    for (int r = 0; r < ROWS; ++r)
    {
        auto &row = rowstripes[r];
        X_WIN = x_w * row.x_spacing_dbu;
        const int N = (int)row.placed_insts.size();
        if (N == 0)
            continue;

        for (int ia = 0 ; ia < N; ia ++)
        {
            inst_info &A = row.placed_insts[ia];

            rect region = compute_optimal_region_for_inst(
                A.id, net_table, pin_table, inst_table, inst2nets);

            long long best_delta = 0;
            int best_r = -1, best_ib = -1;

            auto it_low = y2row_idx.find(region.y_bottom);
            auto it_high = y2row_idx.find(region.y_top);
            if (it_low == y2row_idx.end() || it_high == y2row_idx.end())
                continue;

            int rr_low = it_low->second;
            int rr_high = it_high->second;

            int rr_start = std::max(rr_low, std::max(0, r - MAX_ROW_DELTA));
            int rr_end = std::min(rr_high, std::min(ROWS - 1, r + MAX_ROW_DELTA));

            for (int rr = rr_start; rr <= rr_end; ++rr)
            {
                auto &row2 = rowstripes[rr];
                auto &vec = row2.placed_insts;
                if (vec.empty())
                    continue;

                if (row2.y_origin_dbu < region.y_bottom ||
                    row2.y_origin_dbu > region.y_top)
                    continue;

                auto it = std::lower_bound(
                    vec.begin(), vec.end(), A.x_dbu,
                    [](const inst_info &z, int x)
                    { return z.x_dbu < x; });
                int center = (int)std::distance(vec.begin(), it);
                int left = std::max(0, center - K_NEAR);
                int right = std::min((int)vec.size() - 1, center + K_NEAR);

                for (int ib = left; ib <= right; ++ib)
                {
                    const inst_info &B = vec[ib];
                    if (B.id == A.id)
                        continue;
                    if (std::abs(B.x_dbu - A.x_dbu) > X_WIN)
                        continue;

                    if (B.x_dbu < region.x_left || B.x_dbu > region.x_right)
                        continue;
                    if (B.y_dbu < region.y_bottom || B.y_dbu > region.y_top)
                        continue;

                    bool legal = false;

                    auto t_legal0 = Clock::now();
                    (void)t_legal0;
                    if (r == rr)
                    {
                        legal =  check_legal_swap_same_row_fast(row, ia, ib, width_dbu);
                    }
                    else
                    {
                        legal = check_legal_swap_two_rows_fast(
                            row, ia, row2, ib, width_dbu);
                    }

                    if (!legal)
                        continue;

                    int ax = B.x_dbu;
                    int ay = (r == rr) ? A.y_dbu : row2.y_origin_dbu;
                    int bx = A.x_dbu;
                    int by = (r == rr) ? B.y_dbu : row.y_origin_dbu;

                    long long d = delta_hpwl_cached(
                        A.id, B.id,
                        inst_table, net_table, inst2nets, pin_table,
                        net2hpwl, ax, ay, bx, by);

                    if (d < best_delta)
                    {
                        best_delta = d;
                        best_r = rr;
                        best_ib = ib;
                    }
                }
            }

            if (best_delta < 0 && best_r >= 0)
            {
                any_improved = true;

                auto &rowB = rowstripes[best_r];
                auto &B = rowB.placed_insts[best_ib];

                int Ax = B.x_dbu, Ay = B.y_dbu;
                int Bx = A.x_dbu, By = A.y_dbu;

                inst_table[A.id].x_dbu = Ax;
                inst_table[A.id].y_dbu = Ay;
                inst_table[B.id].x_dbu = Bx;
                inst_table[B.id].y_dbu = By;
                std::string tmp_orient = inst_table[A.id].orient;
                inst_table[A.id].orient = inst_table[B.id].orient;
                inst_table[B.id].orient = tmp_orient;

                inst_info a_new = inst_table[A.id];
                inst_info b_new = inst_table[B.id];

                row.placed_insts[ia] = b_new;
                if (best_r == r)
                    row.placed_insts[best_ib] = a_new;
                else
                    rowB.placed_insts[best_ib] = a_new;

                total_hpwl += best_delta;

                auto t_hpwl0 = Clock::now();
                (void)t_hpwl0;

                for (const auto &netname : inst2nets[A.id])
                {
                    long long newv = calculate_HPWL(
                        net_table[netname].connected_insts,
                        inst_table, pin_table);
                    net2hpwl[netname] = newv;
                }
                for (const auto &netname : inst2nets[B.id])
                {
                    long long newv = calculate_HPWL(
                        net_table[netname].connected_insts,
                        inst_table, pin_table);
                    net2hpwl[netname] = newv;
                }
            }
        }
    }

    return any_improved;
}

static bool vertical_swap_one_pass(
    vector<RowStripe> &rowstripes,
    unordered_map<string, inst_info> &inst_table,
    unordered_map<string, net_map> &net_table,
    unordered_map<string, vector<string>> &inst2nets,
    unordered_map<string, pin_map> &pin_table,
    unordered_map<string, int> &width_dbu,
    int k_neighbors,
    long long &total_hpwl,
    unordered_map<string, long long> &net2hpwl)
{
    bool any_improved = false;
    const int ROWS = (int)rowstripes.size();
    if (ROWS <= 1)
        return false;

    for (int r = 0; r < ROWS; ++r)
    {
        auto &row = rowstripes[r];
        const int N = (int)row.placed_insts.size();
        if (N == 0)
            continue;

        for (int ia = 0; ia < N; ++ia)
        {
            inst_info &A = row.placed_insts[ia];
            if (A.mov_or_fix != "PLACED")
                continue;

            rect region = compute_optimal_region_for_inst(
                A.id, net_table, pin_table, inst_table, inst2nets);

            int row_mid_y = row.y_origin_dbu;
            int reg_mid_y = (region.y_bottom + region.y_top) / 2;

            if (reg_mid_y >= row.y_origin_dbu &&
                reg_mid_y <= row.y_origin_dbu)
            {
                continue;
            }

            vector<int> dr_order;
            if (reg_mid_y > row_mid_y)
                dr_order = {+1, -1, +2, -2};
            else
                dr_order = {-1, +1, -2, +2};

            const int W = 40 * row.x_spacing_dbu;
            const int y_med = (region.y_bottom + region.y_top) / 2;

            vector<tuple<int, int, int>> pool;

            for (int dr : dr_order)
            {
                int tr = r + dr;
                if (tr < 0 || tr >= ROWS)
                    continue;
                auto &rowT = rowstripes[tr];

                for (int ib = 0; ib < (int)rowT.placed_insts.size(); ++ib)
                {
                    const auto &B = rowT.placed_insts[ib];
                    if (B.id == A.id)
                        continue;
                    if (B.mov_or_fix != "PLACED")
                        continue;

                    if (B.x_dbu < A.x_dbu - W || B.x_dbu > A.x_dbu + W)
                        continue;

                    int approx_gain = std::abs(A.y_dbu - y_med) - std::abs(rowT.y_origin_dbu - y_med);

                    pool.emplace_back(approx_gain, tr, ib);
                }
            }

            if (pool.empty())
                continue;

            if ((int)pool.size() > k_neighbors)
            {
                std::nth_element(pool.begin(),
                                 pool.begin() + k_neighbors,
                                 pool.end(),
                                 [](const auto &p, const auto &q)
                                 { return std::get<0>(p) > std::get<0>(q); });
                pool.resize(k_neighbors);
            }
            else
            {
                std::sort(pool.begin(), pool.end(),
                          [](const auto &p, const auto &q)
                          { return std::get<0>(p) > std::get<0>(q); });
            }

            long long best_delta = 0;
            int best_tr = -1, best_ib = -1;

            for (auto &cand : pool)
            {
                int tr = std::get<1>(cand);
                int ib = std::get<2>(cand);
                auto &rowT = rowstripes[tr];

                bool legal = check_legal_swap_two_rows_fast(
                    row, ia, rowT, ib, width_dbu);
                if (!legal)
                    continue;

                const auto &B = rowT.placed_insts[ib];

                int ax = B.x_dbu;
                int ay = rowT.y_origin_dbu;
                int bx = A.x_dbu;
                int by = row.y_origin_dbu;

                long long d = delta_hpwl_cached(
                    A.id, B.id,
                    inst_table, net_table, inst2nets, pin_table,
                    net2hpwl, ax, ay, bx, by);

                if (d < best_delta)
                {
                    best_delta = d;
                    best_tr = tr;
                    best_ib = ib;
                }
            }

            if (best_ib >= 0 && best_delta < 0)
            {
                any_improved = true;
                total_hpwl += best_delta;

                auto &rowT = rowstripes[best_tr];
                auto &B = rowT.placed_insts[best_ib];

                int Ax = B.x_dbu, Ay = B.y_dbu;
                int Bx = A.x_dbu, By = A.y_dbu;

                inst_table[A.id].x_dbu = Ax;
                inst_table[A.id].y_dbu = Ay;
                inst_table[B.id].x_dbu = Bx;
                inst_table[B.id].y_dbu = By;

                string tmp_orient = inst_table[A.id].orient;
                inst_table[A.id].orient = inst_table[B.id].orient;
                inst_table[B.id].orient = tmp_orient;

                inst_info a_new = inst_table[A.id];
                inst_info b_new = inst_table[B.id];

                row.placed_insts[ia] = b_new;
                rowT.placed_insts[best_ib] = a_new;

                for (const auto &netname : inst2nets[A.id])
                {
                    long long newv = calculate_HPWL(
                        net_table[netname].connected_insts,
                        inst_table, pin_table);
                    net2hpwl[netname] = newv;
                }
                for (const auto &netname : inst2nets[B.id])
                {
                    long long newv = calculate_HPWL(
                        net_table[netname].connected_insts,
                        inst_table, pin_table);
                    net2hpwl[netname] = newv;
                }
            }
        }
    }
    return any_improved;
}

static bool local_reorder_w3(
    RowStripe &row,
    unordered_map<string, int> &width_dbu,
    unordered_map<string, inst_info> &inst_table,
    unordered_map<string, net_map> &net_table,
    unordered_map<string, vector<string>> &inst2nets,
    unordered_map<string, pin_map> &pin_table,
    long long &total_hpwl)
{
    bool improved = false;
    if (row.placed_insts.size() < 3)
        return false;

    const int row_xL = row.x_origin_dbu;
    const int row_xR = row.x_origin_dbu + row.x_sites * row.x_spacing_dbu;

    const int perms[6][3] = {
        {0, 1, 2},
        {0, 2, 1},
        {1, 0, 2},
        {1, 2, 0},
        {2, 0, 1},
        {2, 1, 0}};

    for (int i = 0; i + 2 < (int)row.placed_insts.size(); ++i)
    {
        inst_info c0 = row.placed_insts[i];
        inst_info c1 = row.placed_insts[i + 1];
        inst_info c2 = row.placed_insts[i + 2];

        if (!width_dbu.count(c0.type) ||
            !width_dbu.count(c1.type) ||
            !width_dbu.count(c2.type))
            continue;

        int w0 = width_dbu[c0.type];
        int w1 = width_dbu[c1.type];
        int w2 = width_dbu[c2.type];

        int x_start = c0.x_dbu;
        int old_end = max({c0.x_dbu + w0,
                           c1.x_dbu + w1,
                           c2.x_dbu + w2});

        unordered_set<string> affected_nets;
        for (auto &id : {c0.id, c1.id, c2.id})
        {
            auto it = inst2nets.find(id);
            if (it != inst2nets.end())
            {
                affected_nets.insert(it->second.begin(), it->second.end());
            }
        }

        if (affected_nets.empty())
            continue;

        long long old_cost = 0;
        for (const auto &netname : affected_nets)
        {
            auto &net = net_table[netname];
            old_cost += calculate_HPWL(net.connected_insts, inst_table, pin_table);
        }

        long long best_delta = 0;
        int best_perm_idx = -1;

        int orig_x0 = inst_table[c0.id].x_dbu;
        int orig_x1 = inst_table[c1.id].x_dbu;
        int orig_x2 = inst_table[c2.id].x_dbu;

        for (int p = 0; p < 6; ++p)
        {
            int order0 = perms[p][0];
            int order1 = perms[p][1];
            int order2 = perms[p][2];

            int x_cur = x_start;

            auto place_one = [&](inst_info &c, int w) -> pair<int, int>
            {
                int L = x_cur;
                int R = L + w;
                x_cur = R;
                return {L, R};
            };

            inst_info *cells[3] = {&c0, &c1, &c2};
            int widths[3] = {w0, w1, w2};

            auto [L0, R0] = place_one(*cells[order0], widths[order0]);
            auto [L1, R1] = place_one(*cells[order1], widths[order1]);
            auto [L2, R2] = place_one(*cells[order2], widths[order2]);

            if (!inside_row_usable_range(L0, R0, row_xL, row_xR) ||
                !inside_row_usable_range(L1, R1, row_xL, row_xR) ||
                !inside_row_usable_range(L2, R2, row_xL, row_xR))
                continue;

            if (!no_overlap_with_blocks(L0, R0, row.row_blocks) ||
                !no_overlap_with_blocks(L1, R1, row.row_blocks) ||
                !no_overlap_with_blocks(L2, R2, row.row_blocks))
                continue;

            inst_table[cells[order0]->id].x_dbu = L0;
            inst_table[cells[order1]->id].x_dbu = L1;
            inst_table[cells[order2]->id].x_dbu = L2;

            long long new_cost = 0;
            for (const auto &netname : affected_nets)
            {
                auto &net = net_table[netname];
                new_cost += calculate_HPWL(net.connected_insts, inst_table, pin_table);
            }

            long long delta = new_cost - old_cost;
            if (delta < best_delta)
            {
                best_delta = delta;
                best_perm_idx = p;
            }

            inst_table[c0.id].x_dbu = orig_x0;
            inst_table[c1.id].x_dbu = orig_x1;
            inst_table[c2.id].x_dbu = orig_x2;
        }

        if (best_perm_idx >= 0 && best_delta < 0)
        {
            int order0 = perms[best_perm_idx][0];
            int order1 = perms[best_perm_idx][1];
            int order2 = perms[best_perm_idx][2];

            inst_info *cells[3] = {&c0, &c1, &c2};
            int widths[3] = {w0, w1, w2};

            int x_cur = x_start;
            auto place_one = [&](inst_info &c, int w) -> int
            {
                int L = x_cur;
                x_cur = L + w;
                return L;
            };

            int new_x0 = place_one(*cells[order0], widths[order0]);
            int new_x1 = place_one(*cells[order1], widths[order1]);
            int new_x2 = place_one(*cells[order2], widths[order2]);

            inst_table[cells[order0]->id].x_dbu = new_x0;
            inst_table[cells[order1]->id].x_dbu = new_x1;
            inst_table[cells[order2]->id].x_dbu = new_x2;

            row.placed_insts[i] = inst_table[cells[order0]->id];
            row.placed_insts[i + 1] = inst_table[cells[order1]->id];
            row.placed_insts[i + 2] = inst_table[cells[order2]->id];

            std::sort(row.placed_insts.begin(), row.placed_insts.end(),
                      [](const inst_info &a, const inst_info &b)
                      {
                          return a.x_dbu < b.x_dbu;
                      });

            total_hpwl += best_delta;
            improved = true;
        }
    }

    return improved;
}

void parseLEF(ifstream &lef, unordered_map<string, macro_info> &library_macros)
{
    cout << "Reading LEF...\n";
    string line;
    while (getline(lef, line))
    {
        std::istringstream lef_info(line);
        string word;
        lef_info >> word;

        if (word == "DATABASE")
        {
            string dbu_per_micron;
            lef_info >> word;
            lef_info >> dbu_per_micron;
            dbu = stoi(dbu_per_micron);
            cout << "DBU per micron: " << dbu_per_micron << endl;
        }

        if (word == "SITE")
        {
            while (getline(lef, line))
            {
                if (line.find("SIZE") != string::npos)
                {
                    std::istringstream size_info(line);
                    string skip;
                    string X_size_micron, Y_size_micron;
                    size_info >> skip >> X_size_micron >> skip >> Y_size_micron;
                    cout << "Site Size: " << X_size_micron << " x " << Y_size_micron << endl;
                    break;
                }
            }
        }
        if (word == "MACRO")
        {
            string macro_name;
            lef_info >> macro_name;
            macro_info current_macro;
            while (getline(lef, line))
            {
                if (line.find("CLASS") != string::npos)
                {
                    std::istringstream class_info(line);
                    string skip, macro_class;
                    class_info >> skip >> macro_class;
                    current_macro.class_type = macro_class;
                }
                else if (line.find("SIZE") != string::npos)
                {
                    std::istringstream size_info(line);
                    string skip;
                    double X_size, Y_size;
                    size_info >> skip >> X_size >> skip >> Y_size;
                    current_macro.size_x_micron = X_size;
                    current_macro.size_y_micron = Y_size;
                }
                else if (line.find("SITE") != string::npos)
                {
                    std::istringstream site(line);
                    string skip, site_name;
                    site >> skip >> site_name;
                    current_macro.site = site_name;
                }
                if (line.find("END") != string::npos && line.find(macro_name) != string::npos)
                {
                    break;
                }
            }
            library_macros.insert({macro_name, current_macro});
        }
    }
}

void parseDEF(ifstream &def, vector<row_info> &row_table,
              unordered_map<string, inst_info> &inst_table,
              unordered_map<string, pin_map> &pin_table,
              unordered_map<string, net_map> &net_table,
              unordered_map<string, inst_info> &block_map)
{
    cout << "Reading DEF...\n";
    string line;
    while (getline(def, line))
    {
        std::istringstream def_info(line);
        string word;
        def_info >> word;
        if (word == "UNITS")
        {
            string dbu_per_micron;
            def_info >> word >> word >> dbu_per_micron;
            cout << "DBU per micron: " << dbu_per_micron << endl;
        }
        if (word == "ROW")
        {
            string row_name, site, origin_x_dbu, origin_y_dbu, orient, x_site_size, y_site_size, x_spacing_dbu, y_spacing_dbu, skip;
            def_info >> row_name >> site >> origin_x_dbu >> origin_y_dbu >> orient >> skip >> x_site_size >> skip >> y_site_size >> skip >> x_spacing_dbu >> y_spacing_dbu;
            row_info current_row;
            current_row.row_name = row_name;
            current_row.site = site;
            current_row.origin_x_dbu = stoi(origin_x_dbu);
            current_row.origin_y_dbu = stoi(origin_y_dbu);
            current_row.orient = orient;
            current_row.x_site_size = stoi(x_site_size);
            current_row.y_site_size = stoi(y_site_size);
            current_row.x_spacing_dbu = stoi(x_spacing_dbu);
            row_table.push_back(current_row);
        }
        if (word == "COMPONENTS")
        {
            int num_components;
            def_info >> num_components;
            for (int i = num_components; i >= 1; i--)
            {
                getline(def, line);
                std::istringstream comp_info(line);
                string skip, comp_num, comp_type;
                inst_info current_inst;
                comp_info >> skip >> comp_num >> comp_type;
                current_inst.id = comp_num;
                current_inst.type = comp_type;
                int count = 0;
                while (line.find("+") == string::npos)
                {
                    getline(def, line);
                    count++;
                }
                string mov_or_fix, x_dbu, y_dbu, orient;
                if (count == 0)
                {
                    comp_info >> skip >> mov_or_fix >> skip >> x_dbu >> y_dbu >> skip >> orient;
                }
                else
                {
                    std::istringstream place_info(line);
                    place_info >> skip >> mov_or_fix >> skip >> x_dbu >> y_dbu >> skip >> orient;
                }
                while (line.find(";") == string::npos)
                {
                    getline(def, line);
                }
                current_inst.mov_or_fix = mov_or_fix;
                current_inst.x_dbu = stoi(x_dbu);
                current_inst.y_dbu = stoi(y_dbu);
                current_inst.orient = orient;
                if (mov_or_fix == "FIXED")
                {
                    block_map.insert({comp_num, current_inst});
                }

                inst_table.insert({comp_num, current_inst});
            }
        }
        if (word == "PINS")
        {
            int num_pins;
            def_info >> num_pins;
            for (int i = 0; i < num_pins; i++)
            {
                getline(def, line);
                std::istringstream pin_info(line);
                pin_map current_pin;
                string pin_name, pin_in_net, pin_x_dbu, pin_y_dbu, orient, skip;
                pin_info >> skip >> pin_name >> pin_in_net;
                current_pin.net_name = pin_in_net;
                while (line.find("PLACED") == string::npos)
                {
                    getline(def, line);
                }
                std::istringstream placed_info(line);
                placed_info >> skip >> skip >> skip >> pin_x_dbu >> pin_y_dbu >> skip >> orient;
                current_pin.x_dbu = stoi(pin_x_dbu);
                current_pin.y_dbu = stoi(pin_y_dbu);
                current_pin.orient = orient;
                pin_table.insert({pin_name, current_pin});
            }
        }
        if (word == "NETS")
        {
            int num_nets;
            def_info >> num_nets;
            for (int i = 0; i < num_nets; i++)
            {
                getline(def, line);
                std::istringstream net_info(line);
                string skip, net_name;
                net_map current_net;
                current_net.connected_insts.clear();
                net_info >> skip >> net_name;

                getline(def, line);
                string tmp;
                while (line.find(";") == string::npos)
                {
                    tmp += " " + line;
                    getline(def, line);
                }
                tmp += ";";
                for (char &c : tmp)
                {
                    if (c == '(' || c == ')')
                        c = ' ';
                }
                std::istringstream connect_info(tmp);
                string insts, part;
                do
                {
                    connect_info >> insts >> part;
                    if (insts == "PIN")
                        insts = part;
                    if (insts == ";")
                        break;
                    current_net.connected_insts.push_back(insts);
                } while (true);
                net_table.insert({net_name, current_net});
            }
        }
    }
}

static std::string ltrim_local(const std::string &s)
{
    size_t i = 0;
    while (i < s.size() && std::isspace((unsigned char)s[i]))
        ++i;
    return s.substr(i);
}

#include <filesystem>
#include <cerrno>
#include <cstring>

namespace fs = std::filesystem;

void rewrite_def_coords_only(
    std::string &in_def,
    std::string &out_def,
    std::unordered_map<std::string, inst_info> &inst_table,
    std::vector<row_info> &row_table)
{
    (void)row_table;

    try
    {
        fs::path out_path(out_def);
        fs::path parent = out_path.parent_path();
        if (!parent.empty() && !fs::exists(parent))
        {
            fs::create_directories(parent);
            std::cout << "[INFO] Created output dir: " << parent << "\n";
        }
    }
    catch (const std::exception &e)
    {
        std::cerr << "[ERROR] create_directories failed for \"" << out_def
                  << "\": " << e.what() << "\n";
    }

    std::ifstream in(in_def);
    if (!in.is_open())
    {
        std::cerr << "[ERROR] Cannot open input DEF: " << in_def
                  << " (errno=" << errno << " " << std::strerror(errno) << ")\n";
        return;
    }

    std::ofstream out(out_def);
    if (!out.is_open())
    {
        std::cerr << "[ERROR] Cannot open output DEF: " << out_def
                  << " (errno=" << errno << " " << std::strerror(errno) << ")\n";
        return;
    }

    std::string line;
    bool in_components = false;
    std::string current_inst_name;
    long long updated_cnt = 0;

    while (std::getline(in, line))
    {
        std::string trimmed = ltrim_local(line);

        if (trimmed.rfind("COMPONENTS", 0) == 0)
        {
            in_components = true;
            current_inst_name.clear();
            out << line << "\n";
            continue;
        }
        if (trimmed.rfind("END COMPONENTS", 0) == 0)
        {
            in_components = false;
            current_inst_name.clear();
            out << line << "\n";
            continue;
        }

        if (in_components)
        {
            if (trimmed.rfind("- ", 0) == 0)
            {
                std::istringstream iss(trimmed);
                std::string dash, name;
                iss >> dash >> name;
                current_inst_name = name;

                auto itInst = inst_table.find(current_inst_name);
                bool has_place = (trimmed.find("+ PLACED") != std::string::npos) ||
                                 (trimmed.find("+ FIXED") != std::string::npos) ||
                                 (trimmed.find("+ UNPLACED") != std::string::npos);

                if (itInst != inst_table.end() && has_place)
                {
                    const inst_info &inst = itInst->second;

                    size_t plusPos = line.find('+');
                    if (plusPos == std::string::npos)
                    {
                        out << line << "\n";
                    }
                    else
                    {
                        std::string prefix = line.substr(0, plusPos);
                        out << prefix
                            << "+ " << inst.mov_or_fix
                            << " ( " << inst.x_dbu << " " << inst.y_dbu << " ) "
                            << inst.orient << "\n";
                        ++updated_cnt;
                    }
                    continue;
                }
                else
                {
                    out << line << "\n";
                    continue;
                }
            }

            if (!current_inst_name.empty() &&
                (trimmed.rfind("+", 0) == 0 ||
                 trimmed.find("+ PLACED") != std::string::npos ||
                 trimmed.find("+ FIXED") != std::string::npos ||
                 trimmed.find("+ UNPLACED") != std::string::npos))
            {
                auto itInst = inst_table.find(current_inst_name);
                if (itInst != inst_table.end())
                {
                    const inst_info &inst = itInst->second;

                    size_t plusPos = line.find('+');
                    if (plusPos == std::string::npos)
                    {
                        out << line << "\n";
                    }
                    else
                    {
                        std::string prefix = line.substr(0, plusPos);
                        out << prefix
                            << "+ " << inst.mov_or_fix
                            << " ( " << inst.x_dbu << " " << inst.y_dbu << " ) "
                            << inst.orient << " ;\n";
                        ++updated_cnt;
                    }
                    continue;
                }
            }
        }

        out << line << "\n";
    }

    in.close();
    out.close();

    std::cout << "[INFO] rewrite_def_coords_only: updated "
              << updated_cnt << " components for " << out_def << "\n";
}

int main(int argc, char *argv[])
{
    using namespace std::chrono;
    auto start = high_resolution_clock::now();
    if (argc < 4)
    {
        cerr << "Usage: " << argv[0] << " <lef_file> <def_file>" << endl;
        return 1;
    }

    ifstream lef(argv[1]);
    if (!lef.is_open())
    {
        cerr << "Error: Cannot open file " << argv[1] << endl;
        return 1;
    }
    ifstream def(argv[2]);
    if (!def.is_open())
    {
        cerr << "Error: Cannot open file " << argv[2] << endl;
        return 1;
    }
    ifstream def_output(argv[3]);

    unordered_map<string, macro_info> library_macros;
    vector<row_info> row_table;
    unordered_map<int, int> y2row_idx;
    unordered_map<string, inst_info> inst_table;
    unordered_map<string, pin_map> pin_table;
    unordered_map<string, net_map> net_table;
    unordered_map<string, inst_info> block_map;

    parseLEF(lef, library_macros);
    parseDEF(def, row_table, inst_table, pin_table, net_table, block_map);
    auto now = chrono::high_resolution_clock::now();
    cout << " Time: " << chrono::duration_cast<chrono::milliseconds>(now - start).count() << endl;

    vector<RowStripe> row_stripes = make_cell_map(row_table, inst_table, block_map);
    calculate_block_bound(block_map, library_macros, row_stripes);

    unordered_map<string, vector<string>> inst2nets = build_inst2nets(net_table);
    unordered_map<string, int> width_dbu = build_macro_width_dbu(library_macros);
    makey2row_idx(row_stripes, y2row_idx);
    now = chrono::high_resolution_clock::now();

    auto net2hpwl = build_net2hpwl_cache(net_table, inst_table, pin_table);
    long long total_hpwl = 0;
    for (auto &kv : net2hpwl)
        total_hpwl += kv.second;

    cout << "Initial HPWL: " << total_hpwl << endl;
    int x_w = 0;
    int max_row_delta = 0;
    int K_near_for_GS = 0;
    int vs_k_neighbors = 0;
    int max_outer_iters = 0;
    int no_improve_rounds = 0;
    bool flag;
    bool flag1;

    if (inst_table.size() > 200000 && inst_table.size() < 600000)
    {
        x_w = 20;
        K_near_for_GS = 8;
        max_row_delta = 4;
        vs_k_neighbors = 10;
        max_outer_iters = 2;
        TIME_LIMIT_MS = 200000;
        flag = true;
        flag1 = true;
    }
    else if (inst_table.size() >= 600000)
    {
        x_w = 20;
        K_near_for_GS = 3;
        max_row_delta = 3;
        vs_k_neighbors = 5;
        max_outer_iters = 2;
        TIME_LIMIT_MS = 200000;
        flag = true;
        flag1 = true;
    }
    else
    {
        x_w = 40;
        K_near_for_GS = 20;
        max_row_delta = 10;
        vs_k_neighbors = 50;
        max_outer_iters = 8;
        TIME_LIMIT_MS = 270000;
        flag = true;
        flag1 = true;
    }

    for (int iter = 0; iter < max_outer_iters; ++iter)
    {
        bool improved_round = false;
        auto now = chrono::high_resolution_clock::now();
        if (chrono::duration_cast<chrono::milliseconds>(now - start).count() > TIME_LIMIT_MS)
        {
            cout << "Time limit reached, stop optimization.\n";
            cout << " Time: " << chrono::duration_cast<chrono::milliseconds>(now - start).count() << endl;
            break;
        }

        bool imp_gs = global_swap_one_pass(
            row_stripes, inst_table, net_table, inst2nets,
            pin_table, width_dbu, max_row_delta, total_hpwl,
            net2hpwl, K_near_for_GS, x_w, y2row_idx);
        improved_round |= imp_gs;
        cout << "[Iter " << iter << "][GS ] HPWL = " << total_hpwl << (imp_gs ? " (improved)" : "") << "\n";
        now = chrono::high_resolution_clock::now();
        if (chrono::duration_cast<chrono::milliseconds>(now - start).count() > TIME_LIMIT_MS)
        {
            cout << "Time limit reached, stop optimization.\n";
            cout << " Time: " << chrono::duration_cast<chrono::milliseconds>(now - start).count() << endl;
            break;
        }

        bool imp_vs = vertical_swap_one_pass(
            row_stripes, inst_table, net_table, inst2nets,
            pin_table, width_dbu, vs_k_neighbors, total_hpwl, net2hpwl);
        improved_round |= imp_vs;
        cout << "[Iter " << iter << "][VS ] HPWL = " << total_hpwl << (imp_vs ? " (improved)" : "") << "\n";
        now = chrono::high_resolution_clock::now();
        if (chrono::duration_cast<chrono::milliseconds>(now - start).count() > TIME_LIMIT_MS)
        {
            cout << "Time limit reached, stop optimization.\n";
            cout << " Time: " << chrono::duration_cast<chrono::milliseconds>(now - start).count() << endl;
            break;
        }

        bool imp_lr = false;
        for (auto &row : row_stripes)
        {
            bool row_improved = local_reorder_w3(
                row, width_dbu, inst_table, net_table, inst2nets, pin_table, total_hpwl);
            imp_lr |= row_improved;
        }
        improved_round |= imp_lr;
        cout << "[Iter " << iter << "][LR ] HPWL = " << total_hpwl << (imp_lr ? " (improved)" : "") << "\n";
        now = chrono::high_resolution_clock::now();
        if (chrono::duration_cast<chrono::milliseconds>(now - start).count() > TIME_LIMIT_MS)
        {
            cout << "Time limit reached, stop optimization.\n";
            cout << " Time: " << chrono::duration_cast<chrono::milliseconds>(now - start).count() << endl;
            break;
        }
        net2hpwl = build_net2hpwl_cache(net_table, inst_table, pin_table);
        total_hpwl = 0;
        for (auto &kv : net2hpwl)
            total_hpwl += kv.second;

        if (!improved_round)
        {
            ++no_improve_rounds;
            if (no_improve_rounds >= 2)
                break;
        }
        else
        {
            no_improve_rounds = 0;
        }
        now = chrono::high_resolution_clock::now();
        if (chrono::duration_cast<chrono::milliseconds>(now - start).count() > TIME_LIMIT_MS)
        {
            cout << "Time limit reached, stop optimization.\n";
            break;
        }
    }

    net2hpwl = build_net2hpwl_cache(net_table, inst_table, pin_table);
    total_hpwl = 0;
    for (auto &kv : net2hpwl)
        total_hpwl += kv.second;
    cout << "Final HPWL: " << total_hpwl << endl;

    string input_def = argv[2];
    string output_def = argv[3];
    rewrite_def_coords_only(input_def, output_def, inst_table, row_table);

    auto end = high_resolution_clock::now();
    auto duration = duration_cast<milliseconds>(end - start);
    cout << "Execution time: " << duration.count() << " milliseconds" << endl;
    return 0;
}
