import uproot
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import factorial
import pandas as pd
import os
import matplotlib.pyplot as plt  # Add for plotting

# Define the Poisson function
def poisson(x, norm, mean):
    return norm * (np.exp(-mean) * mean**x / factorial(x))

# List of full ROOT file paths
filepaths = [
    r"/content/ana_211_10_2.root",
    r"/content/ana_211_10_5.root",
    r"/content/ana_211_10_8.root",
    r"/content/ana_211_10_10.root",
    r"/content/ana_211_10_20.root",
]

# Constants
momentum = 10
particle = 211

# Collect results
results = []

# Create output directory for plots
plot_dir = "poisson_fit_plots"
os.makedirs(plot_dir, exist_ok=True)

# Loop over each file
for filepath in filepaths:
    filename = os.path.basename(filepath)

    try:
        eta = int(filename.split("_")[-1].split(".")[0])
    except Exception:
        print(f"⚠️ Could not extract eta from filename: {filename}")
        continue

    if not os.path.isfile(filepath):
        print(f"❌ File not found: {filepath}")
        continue

    folder_name = "pidGas"
    histogram_name = "npe_dist_Gas"

    with uproot.open(filepath) as file:
        full_hist_path = f"{folder_name}/{histogram_name}"
        if full_hist_path not in file:
            print(f"❌ Histogram '{full_hist_path}' not found in {filename}")
            continue

        histogram = file[full_hist_path]
        bin_contents = np.array(histogram.values())
        bin_edges = np.array(histogram.axis().edges())
        bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

        try:
            popt, pcov = curve_fit(
                poisson, bin_centers, bin_contents,
                p0=[np.max(bin_contents), np.mean(bin_centers)]
            )

            norm_val = popt[0]
            mean_val = popt[1]
            mean_sigma = np.sqrt(pcov[1][1])
            poisson_sigma = np.sqrt(mean_val)

            print(f"✅ Fit successful for {filename}:")
            print(f"   Eta           = {eta}")
            print(f"   Mean          = {mean_val:.4f}")
            print(f"   Fit σ (mean)  = {mean_sigma:.4f}")
            print(f"   Poisson σ     = {poisson_sigma:.4f}")
            print(f"   Norm          = {norm_val:.4f}")
            print()

            # Save plot
            plt.figure(figsize=(8, 5))
            plt.bar(bin_centers, bin_contents, width=bin_edges[1]-bin_edges[0], color='skyblue', label='Histogram', edgecolor='black')
            x_fit = np.arange(int(bin_edges[0]), int(bin_edges[-1]) + 1)
            y_fit = poisson(x_fit, *popt)
            plt.plot(x_fit, y_fit, 'r--', label=f'Poisson Fit\nMean = {mean_val:.2f} ± {mean_sigma:.2f}')
            plt.title(f"Poisson Fit for eta={eta}")
            plt.xlabel("NPE")
            plt.ylabel("Counts")
            plt.grid(True)
            plt.legend()
            plot_path = os.path.join(plot_dir, f"fit_eta_{eta}.png")
            plt.savefig(plot_path)
            plt.close()

            results.append({
                "Particle": particle,
                "Momentum": momentum,
                "Pseudorapidity": eta,
                "Poisson Mean": mean_val,
                "Fit Sigma (Mean)": mean_sigma,
                "Poisson Sigma": poisson_sigma,
                "Normalization": norm_val
            })

        except RuntimeError:
            print(f"⚠️ Fit did not converge for {filename}")

# Save to Excel
df = pd.DataFrame(results)
output_excel_path = "poisson_fit_results_ana_211_10_eta.xlsx"
df.to_excel(output_excel_path, index=False)
print(f"📁 Results saved to Excel: {output_excel_path}")

# Save to PDF
try:
    import dataframe_image as dfi
    output_pdf_path = "poisson_fit_results_ana_211_10_eta.pdf"
    dfi.export(df, output_pdf_path)
    print(f"🖨️ Results also saved to PDF: {output_pdf_path}")
except ImportError:
    print("⚠️ PDF export skipped (dataframe_image not installed). Run: pip install dataframe_image")

print(f"🖼️ Fit plots saved in directory: {plot_dir}")

