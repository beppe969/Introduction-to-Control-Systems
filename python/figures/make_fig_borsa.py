"""Build the stock-price signal in Figure 2.2 from the accompanying CSV."""
import csv
from datetime import date
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# Microsoft Corporation (MSFT) daily closing prices, April 2026, USD.
# Chronological order for the plot; the table is displayed with most recent date first.
with Path(__file__).with_name("fig-borsa-msft-april2026.csv").open(newline="") as stream:
    data = [(date.fromisoformat(row["Date"]), float(row["Close"]))
            for row in csv.DictReader(stream)]

prices = np.array([p for _, p in data])
k = np.arange(len(prices))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "ps.useafm": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig = plt.figure(figsize=(13.0, 4.4))
# Left: table; right: signal plot. Use a layout similar to the original fig-borsa.
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.95], wspace=0.20)

ax_table = fig.add_subplot(gs[0, 0])
ax_table.axis('off')

# Most recent trading day first, as in the original figure.
table_data = [[d.strftime("%d-%b-%y").lstrip("0"), f"{p:.2f}"] for d, p in reversed(data)]
table = ax_table.table(
    cellText=table_data,
    colLabels=["Date", "Close Price"],
    cellLoc='left',
    colLoc='center',
    loc='center',
    bbox=[0.00, 0.00, 1.00, 1.00],
)
table.auto_set_font_size(False)
table.set_fontsize(9.0)
table.scale(1.0, 1.28)

# Make the table visually close to the original: heavy black lines and bold header.
for (row, col), cell in table.get_celld().items():
    cell.set_edgecolor('black')
    cell.set_linewidth(1.2)
    cell.PAD = 0.03
    if row == 0:
        cell.set_text_props(weight='bold', ha='center')
    else:
        cell.set_text_props(ha='left')

ax = fig.add_subplot(gs[0, 1])
ax.plot(k, prices, linestyle='None', marker='o', markersize=5.0,
        markerfacecolor='white', markeredgecolor='blue', markeredgewidth=0.8)
ax.set_xlabel(r"Trading day $k$")
ax.set_ylabel(r"Price $x(k)$ [USD]")
ax.set_xlim(-0.5, len(prices) - 0.5)
ax.set_ylim(365, 435)
ax.set_xticks(np.arange(0, len(prices), 2))
ax.set_yticks(np.arange(370, 436, 10))
ax.grid(True, which='major', linestyle=(0, (1, 4)), linewidth=0.6, color='black')
for spine in ax.spines.values():
    spine.set_linewidth(0.6)

outdir = Path("generated_figures")
outdir.mkdir(exist_ok=True)
fig.savefig(outdir / "fig-borsa.pdf", bbox_inches="tight", pad_inches=0.02)
print(f"Saved {outdir / 'fig-borsa.pdf'}")
