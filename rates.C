// Background rates before and after the GAGG veto, and the energy spectrum.
//   root -l -b -q rates.C
//   root -l -b -q 'rates.C("output", 6, 35, 0)'    folder, band [keV], veto threshold [keV]
void rates(TString folder = "output", double low = 6, double high = 35, double threshold = 0)
{
  double edges[41];
  for (int i = 0; i <= 40; ++i) edges[i] = std::pow(10., -1. + 0.1 * i);
  TH1D all("all", ";Energy in the gas [keV];Rate [s^{-1} keV^{-1}]", 40, edges);
  TH1D left("left", "", 40, edges);
  double total[2] = {}, variance[2] = {};

  TSystemDirectory directory("output", folder);
  auto* files = directory.GetListOfFiles();
  if (!files) { Error("rates", "no folder %s", folder.Data()); return; }
  files->Sort();
  printf("%-27s %11s  %-23s  %-23s\n", "", "time [s]", "rate [1/s]", "after veto [1/s]");
  for (auto* entry : *files) {
    TString name = entry->GetName();
    if (!name.EndsWith(".root")) continue;
    TFile file(folder + "/" + name);
    TTreeReader run("run", &file), events("events", &file);
    if (run.IsInvalid() || events.IsInvalid()) { Warning("rates", "%s is incomplete, skipped", name.Data()); continue; }

    TTreeReaderValue<double> orbit(run, "time_s");
    run.Next();
    const double time = *orbit;

    TTreeReaderValue<double> gas(events, "gas_keV"), wall(events, "wall_keV"), cap(events, "cap_keV");
    double n[2] = {};
    while (events.Next()) {
      const bool kept = *wall <= threshold && *cap <= threshold;
      all.Fill(*gas, 1 / time);
      if (kept) left.Fill(*gas, 1 / time);
      if (*gas < low || *gas >= high) continue;
      ++n[0];
      if (kept) ++n[1];
    }
    printf("%-27s %11.4g", name.ReplaceAll(".root", "").Data(), time);
    for (int k = 0; k < 2; ++k) {
      printf("  %.3e +- %.1e  ", n[k] / time, std::sqrt(n[k]) / time);
      total[k] += n[k] / time;
      variance[k] += n[k] / time / time;
    }
    printf("\n");
  }
  printf("%-39s", Form("Total %g-%g keV", low, high));
  for (int k = 0; k < 2; ++k) printf("  %.3e +- %.1e  ", total[k], std::sqrt(variance[k]));
  printf("\n");

  gStyle->SetOptStat(0);
  TCanvas canvas("canvas", "", 900, 600);
  canvas.SetLogx();
  canvas.SetLogy();
  all.Scale(1, "width");
  left.Scale(1, "width");
  all.SetLineColor(kGray + 2);
  left.SetLineColor(kRed + 1);
  for (auto* histogram : {&all, &left}) histogram->SetLineWidth(2);
  if (left.GetMinimum(0) > 0) all.SetMinimum(0.5 * left.GetMinimum(0));
  all.Draw("hist");
  left.Draw("hist same");
  TLegend legend(0.62, 0.77, 0.88, 0.88);
  legend.SetBorderSize(0);
  legend.AddEntry(&all, "All events", "l");
  legend.AddEntry(&left, "After GAGG veto", "l");
  legend.Draw();
  canvas.SaveAs(folder + "/spectrum.png");
}
