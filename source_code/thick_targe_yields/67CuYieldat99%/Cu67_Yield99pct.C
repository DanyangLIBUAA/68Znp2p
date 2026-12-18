// =====================================================================
// Cu67_Yield99pct.C  —— 67Cu 冷却到放射性核纯度 99% 后的剩余产额 (ROOT 宏)
// 输入 (三个文件条件一致: 照射1 h, 束流 1 uA, 截止靶厚 = 质子降到 18 MeV 的深度):
//   67Cu_CutoffThickness_Activity_Results_pikoe.txt   (Cu67Yield7_PIKOE_full3.C 输出)
//   67Cu_CutoffThickness_Activity_Results_incl.txt    (Cu67Yield7_INCL_full2.C 输出)
//   64Cu_Production_Yield_vs_Energy_Time.txt          (Cu64Yieldnew.C 输出)
//   67Cu 取"截止活度_dx"列, 与 64Cu 程序输出的 activity_dx 一致。
// =====================================================================
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <utility>
#include <cmath>

#ifndef NO_ROOT
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TMultiGraph.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TAxis.h"
#endif

// ---- 物理常数 ----
const double kLam64        = std::log(2.0) / 12.7;    // 64Cu 衰变常数 [1/h]
const double kLam67        = std::log(2.0) / 61.83;   // 67Cu 衰变常数 [1/h]
const double kDLam         = kLam64 - kLam67;         // Δλ [1/h]
const double kTargetPurity = 99.0;                    // 目标纯度 [%]
const double kRatioTarget  = 100.0 / kTargetPurity - 1.0;   // 99% 纯度对应的 Y64/Y67 = 1/99

struct Row99 {
   double E, thick;     // 入射能量 [MeV], 截止靶厚 [cm]
   double A67, dA67;    // 67Cu EOB 活度及误差 [mCi/uAh]
   double A64, dA64;    // 64Cu EOB 活度及误差 [mCi/uAh] (dA64 目前为 0)
   double P0;           // EOB 纯度 [%]
   double tc, dtc;      // 冷却时间及误差 [h]
   double Y99, dY99;    // 冷却到 99% 后的 67Cu 产额及误差 [mCi/uA]
   double frac;         // Y99 / A67
};

// 读 67Cu 结果文件: 只解析以数字开头、至少 6 个数值列的数据行
// 列: E, 截止靶厚, 截止活度_dx, d活度_dx, 截止活度_dE, d活度_dE
std::vector<std::vector<double> > Read67(const std::string &fname)
{
   std::vector<std::vector<double> > rows;
   std::ifstream fin(fname.c_str());
   if (!fin) { std::cerr << "[Error] Cannot open file: " << fname << std::endl; return rows; }
   std::string line;
   while (std::getline(fin, line)) {
      std::istringstream ss(line);
      std::vector<double> v(6);
      if (!(ss >> v[0] >> v[1] >> v[2] >> v[3] >> v[4] >> v[5])) continue;
      rows.push_back(v);
   }
   std::cout << "Read " << fname << " : " << rows.size() << " energy points" << std::endl;
   return rows;
}

// 读 64Cu 结果文件: 只解析 "能量  活度" 两列都是数字的数据行
std::vector<std::pair<double, double> > Read64(const std::string &fname)
{
   std::vector<std::pair<double, double> > rows;
   std::ifstream fin(fname.c_str());
   if (!fin) { std::cerr << "[Error] Cannot open file: " << fname << std::endl; return rows; }
   std::string line;
   while (std::getline(fin, line)) {
      std::istringstream ss(line);
      double e, a;
      if (!(ss >> e >> a)) continue;
      rows.push_back(std::make_pair(e, a));
   }
   std::cout << "Read " << fname << " : " << rows.size() << " energy points" << std::endl;
   return rows;
}

// 按能量把 67Cu 和 64Cu 对上, 逐点计算 t_c 和 Y99
std::vector<Row99> Compute(const std::vector<std::vector<double> > &r67,
                           const std::vector<std::pair<double, double> > &r64)
{
   std::vector<Row99> out;
   for (size_t i = 0; i < r67.size(); ++i) {
      const double E = r67[i][0];
      int j64 = -1;
      for (size_t j = 0; j < r64.size(); ++j)
         if (std::fabs(r64[j].first - E) < 1e-6) { j64 = (int)j; break; }
      if (j64 < 0) {
         std::cerr << "[Warning] E = " << E << " MeV not found in 64Cu file, skipping" << std::endl;
         continue;
      }

      Row99 r;
      r.E     = E;
      r.thick = r67[i][1];
      r.A67   = r67[i][2];
      r.dA67  = r67[i][3];
      r.A64   = r64[j64].second;
      r.dA64  = 0.;                              // 64Cu 程序没有给误差
      if (r.A67 <= 0. || r.A64 <= 0.) { std::cerr << "[Warning] Activity <= 0 at E = " << E << " MeV, skipping" << std::endl; continue; }
      r.P0 = 100.0 * r.A67 / (r.A67 + r.A64);
      const double R0 = r.A64 / r.A67;           // EOB 时 Y64/Y67

      // ---- 冷却时间、剩余产额, 以及对 Y67、Y64 的偏导数 ----
      double dtc_dA67, dtc_dA64, dY99_dA67, dY99_dA64;
      if (R0 > kRatioTarget) {                   // 纯度不到 99%, 需要冷却
         r.tc  = std::log(R0 / kRatioTarget) / kDLam;          // t_c = ln(99·Y64/Y67)/Δλ
         r.Y99 = r.A67 * std::exp(-kLam67 * r.tc);              // Y99 = Y67·e^(-λ67·t_c)

         dtc_dA67  = -1.0 / (kDLam * r.A67);                    // ∂t_c/∂Y67
         dtc_dA64  =  1.0 / (kDLam * r.A64);                    // ∂t_c/∂Y64
         dY99_dA67 = std::exp(-kLam67 * r.tc) * (1.0 + kLam67 / kDLam);   // ∂Y99/∂Y67
         dY99_dA64 = -(kLam67 / kDLam) * r.Y99 / r.A64;         // ∂Y99/∂Y64
      } else {                                   // EOB 时已经 >= 99%, 不用冷却
         r.tc  = 0.;
         r.Y99 = r.A67;
         dtc_dA67 = 0.;  dtc_dA64 = 0.;
         dY99_dA67 = 1.; dY99_dA64 = 0.;
      }

      // ---- 误差传递: 各输入的误差乘以对应偏导数, 再平方和开方 ----
      r.dtc  = std::sqrt(std::pow(dtc_dA67  * r.dA67, 2) + std::pow(dtc_dA64  * r.dA64, 2));
      r.dY99 = std::sqrt(std::pow(dY99_dA67 * r.dA67, 2) + std::pow(dY99_dA64 * r.dA64, 2));
      r.frac = r.Y99 / r.A67;
      out.push_back(r);
   }
   return out;
}

void WriteBlock(std::ofstream &fout, const std::string &tag, const std::vector<Row99> &rows)
{
   fout << "------------------------------------------------------------------------------------------------------------------------------------------\n";
   fout << "Model: " << tag << "\n";
   fout << std::setw(8)  << "E(MeV)"
        << std::setw(11) << "Thick(cm)"
        << std::setw(15) << "Y67_EOB"
        << std::setw(14) << "dY67_EOB"
        << std::setw(15) << "Y64_EOB"
        << std::setw(9)  << "P0(%)"
        << std::setw(10) << "t_c(h)"
        << std::setw(9)  << "dt_c(h)"
        << std::setw(15) << "Y67_99pct"
        << std::setw(14) << "dY67_99pct"
        << std::setw(10) << "Y99/Y67" << "\n";
   for (size_t i = 0; i < rows.size(); ++i) {
      const Row99 &r = rows[i];
      fout << std::fixed << std::setprecision(1) << std::setw(8) << r.E
           << std::setprecision(4) << std::setw(11) << r.thick
           << std::scientific << std::setprecision(5)
           << std::setw(15) << r.A67
           << std::setw(14) << std::setprecision(3) << r.dA67
           << std::setw(15) << std::setprecision(5) << r.A64
           << std::fixed << std::setprecision(2)
           << std::setw(9)  << r.P0
           << std::setw(10) << r.tc
           << std::setw(9)  << r.dtc
           << std::scientific << std::setprecision(5)
           << std::setw(15) << r.Y99
           << std::setw(14) << std::setprecision(3) << r.dY99
           << std::fixed << std::setprecision(4)
           << std::setw(10) << r.frac << "\n";
      fout.unsetf(std::ios::floatfield);
   }
   // 最大剩余产额
   size_t ib = 0;
   for (size_t i = 1; i < rows.size(); ++i) if (rows[i].Y99 > rows[ib].Y99) ib = i;
   if (!rows.empty())
      fout << "  -> Max Y67_99pct = " << std::scientific << std::setprecision(4) << rows[ib].Y99
           << " +/- " << std::setprecision(2) << rows[ib].dY99 << " mCi/uAh, 在 E = "
           << std::fixed << std::setprecision(0) << rows[ib].E << " MeV (t_c = "
           << std::setprecision(1) << rows[ib].tc << " h)\n";
   fout.unsetf(std::ios::floatfield);
}

#ifndef NO_ROOT
TGraphErrors *MakeGraph(const std::vector<Row99> &rows, bool coolingTime,
                        int color, int marker, const char *name)
{
   TGraphErrors *g = new TGraphErrors(rows.size());
   g->SetName(name);
   for (size_t i = 0; i < rows.size(); ++i) {
      if (coolingTime) { g->SetPoint(i, rows[i].E, rows[i].tc);  g->SetPointError(i, 0., rows[i].dtc);  }
      else             { g->SetPoint(i, rows[i].E, rows[i].Y99); g->SetPointError(i, 0., rows[i].dY99); }
   }
   g->SetLineColor(color);
   g->SetMarkerColor(color);
   g->SetMarkerStyle(marker);
   g->SetMarkerSize(0.9);
   g->SetLineWidth(2);
   return g;
}

// 坐标轴格式: Times New Roman (132), 轴标题居中, 只画主刻度
void StyleAxes(TMultiGraph *mg)
{
   mg->GetXaxis()->SetTitleFont(132);
   mg->GetXaxis()->SetLabelFont(132);
   mg->GetYaxis()->SetTitleFont(132);
   mg->GetYaxis()->SetLabelFont(132);
   mg->GetXaxis()->SetTitleSize(0.05);
   mg->GetXaxis()->SetTitleOffset(1.3);
   mg->GetXaxis()->SetLabelOffset(0.010);
   mg->GetXaxis()->SetLabelSize(0.045);
   mg->GetXaxis()->CenterTitle();
   mg->GetYaxis()->SetTitleSize(0.05);
   mg->GetYaxis()->SetTitleOffset(1.1);
   mg->GetYaxis()->SetLabelOffset(0.010);
   mg->GetYaxis()->SetLabelSize(0.045);
   mg->GetYaxis()->CenterTitle();
   mg->GetXaxis()->SetNdivisions(10);   // n1=10, n2=0, n3=0 只画主刻度
   mg->GetYaxis()->SetNdivisions(10);
}

void DrawPlot(const std::vector<Row99> &pikoe, const std::vector<Row99> &incl, bool coolingTime,
              const char *cname, const char *axisTitles,
              double lx1, double ly1, double lx2, double ly2, const char *outBase)
{
   TCanvas *c = new TCanvas(cname, cname, 900, 650);
   c->SetLeftMargin(0.13);
   c->SetRightMargin(0.05);
   c->SetTopMargin(0.07);      // 留出 y 轴 x10^{n} 指数的位置
   c->SetBottomMargin(0.14);

   TMultiGraph *mg = new TMultiGraph();
   TLegend *leg = new TLegend(lx1, ly1, lx2, ly2);
   leg->SetTextFont(132);
   leg->SetBorderSize(1);
   leg->SetFillColor(0);
   if (!pikoe.empty()) {
      TGraphErrors *gP = MakeGraph(pikoe, coolingTime, kRed + 1, 20, Form("%s_pikoe", cname));
      mg->Add(gP, "PL");
      leg->AddEntry(gP, "PIKOE", "lep");
   }
   if (!incl.empty()) {
      TGraphErrors *gI = MakeGraph(incl, coolingTime, kBlue + 1, 21, Form("%s_incl", cname));
      mg->Add(gI, "PL");
      leg->AddEntry(gI, "INCL", "lep");
   }
   mg->SetTitle(axisTitles);
   mg->Draw("A");
   StyleAxes(mg);
   leg->Draw();
   c->Modified();
   c->Update();

   c->SaveAs(Form("%s.png", outBase));
   c->SaveAs(Form("%s.pdf", outBase));
}
#endif

void Cu67_Yield99pct(const char *fPikoe = "67Cu_CutoffThickness_Activity_Results_pikoe.txt",
                     const char *fIncl  = "67Cu_CutoffThickness_Activity_Results_incl.txt",
                     const char *f64    = "64Cu_Production_Yield_vs_Energy_Time.txt",
                     const char *fOut   = "67Cu_Yield_99pct_Results.txt")
{
   std::vector<std::pair<double, double> > r64 = Read64(f64);
   if (r64.empty()) return;
   std::vector<Row99> pikoe = Compute(Read67(fPikoe), r64);
   std::vector<Row99> incl  = Compute(Read67(fIncl),  r64);
   if (pikoe.empty() && incl.empty()) return;

   // ---------------- 输出 txt ----------------
   std::ofstream fout(fOut);
   fout << "==========================================================================================================================================\n";
   fout << "Residual 67Cu yield after cooling to 99% radionuclidic purity\n";
   fout << "Conditions: 1 h irradiation, 1 uA beam, cutoff thickness (proton degraded to 18 MeV), same thickness for 67Cu and 64Cu\n";
   fout << "Activity unit: mCi/uAh (activity for 1 uA beam, 1 h irradiation, at EOB and after cooling)\n";
   fout << "EOB purity     P0  = 100 * Y67 / (Y67 + Y64)\n";
   fout << "Cooling time   t_c = ln(99 * Y64 / Y67) / (lam64 - lam67),  T1/2(64Cu) = 12.7 h, T1/2(67Cu) = 61.83 h\n";
   fout << "Residual yield Y67_99pct = Y67_EOB * exp(-lam67 * t_c)\n";
   fout << "Uncertainty: point-by-point error propagation  sigma(f) = sqrt[ (df/dY67 * dY67)^2 + (df/dY64 * dY64)^2 ],  f = t_c or Y67_99pct\n";
   fout << "             dt_c/dY67 = -1/(dlam * Y67),  dt_c/dY64 = 1/(dlam * Y64)\n";
   fout << "             dY99/dY67 = exp(-lam67 * t_c) * (1 + lam67 / dlam),  dY99/dY64 = -(lam67 / dlam) * Y99 / Y64\n";
   fout << "             dY67 from 67Cu input file (from scale factor R, fully correlated across E); dY64 = 0\n";
   fout << "Note: 100 MeV uses uncorrected cross sections; both models give identical results with zero uncertainty\n";
   fout << "==========================================================================================================================================\n";
   if (!pikoe.empty()) WriteBlock(fout, "PIKOE", pikoe);
   if (!incl.empty())  WriteBlock(fout, "INCL",  incl);
   fout.close();
   std::cout << "Results written to: " << fOut << std::endl;

#ifndef NO_ROOT
   // ---------------- ROOT 作图 ----------------
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);

   // 剩余产额随能量增大, 图例放左上
   DrawPlot(pikoe, incl, false, "cYield99",
            ";Proton energy (MeV);^{67}Cu yield at 99% purity (mCi/uAh)",
            0.17, 0.76, 0.40, 0.90, "67Cu_Yield_99pct");
   // 冷却时间随能量减小, 图例放右上
   DrawPlot(pikoe, incl, true, "cCooling99",
            ";Proton energy (MeV);Cooling time to 99% purity (h)",
            0.70, 0.76, 0.93, 0.90, "67Cu_CoolingTime_99pct");
#endif
}

#ifdef NO_ROOT
int main(int argc, char **argv)
{
   if (argc >= 4) Cu67_Yield99pct(argv[1], argv[2], argv[3]);
   else           Cu67_Yield99pct();
   return 0;
}
#endif
