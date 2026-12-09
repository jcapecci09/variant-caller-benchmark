"""Generates figures from benchmarking

May have to change input csv on line 241

Author: Jimmy Capecci
"""

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from datetime import datetime
import os
import numpy as np

def to_minutes(time: str) -> float:
    """Converts HH:MM:SS or MM:SS values into
    decimal minutes

    :param time: time to convert
    :raises ValueError: raise error if given unexpected value
    :return: time in decimal minute
    """

    # split time by :
    time_split = time.split(':')

    # if format is MM:SS
    if len(time_split) == 2:
        minutes, seconds = time_split
        return (int(minutes) + float(seconds) / 60) 

    # if fromat is HH:MM:SS
    elif len(time_split) == 3:
        hours, minutes, seconds = time_split
        return ((int(hours) * 60) + int(minutes) + (float(seconds) / 60))

    raise ValueError(f"Unexpected time format: {time}")


def sanitize_filename(name: str) -> str:
    """Replace characters that are 
    unsuitable in output filenames

    :param name: filepath to sanitize
    :return: clean filepath
    """
    return (
        name.replace(" ", "_")
        .replace("(", "")
        .replace(")", "")
        .replace("/", "_")
    )


def boxplots(df: pd.DataFrame, x_axis: str, metrics: list[str], chr_name: str):
    """creates one fixed-scale box plot per accuracy metric, grouped by coverage and tool.

    :param df: dataframe to use
    :param x_axis: value to plot on x-axis
    :param metrics: metrics to plot
    """

    TOOL_PALETTE = {
    "BCFtools": "#4477AA",  # Deep navy / HTSlib-inspired blue
    "FreeBayes": "#EE6677",  # Warm amber-orange
    "GATK HaplotypeCaller": "#228833",  # Deep forest/emerald green
    }

    sns.set_theme(style="ticks")

    for stat in metrics:
        fig, ax = plt.subplots(figsize=(8, 5))

        sns.boxplot(
        data=df,
        x=x_axis,
        y=stat,
        hue="Tool",
        palette=TOOL_PALETTE,
        width=0.6,
        boxprops={"alpha": 0.75},
        ax=ax,)


        # ax.set_xticks(cov_ticks)
        ax.set_xlabel(x_axis)
        ax.set_ylabel(f"{stat.replace('-', ' ')}")
        ax.set_title(f"{stat.replace('_', ' ')} across Coverage")
        ax.minorticks_on()
        ax.tick_params(which="minor", axis='y', length=3, width=0.8, color="gray", direction='in')
        ax.tick_params(axis='x', which='minor', bottom=False, top=False)
        ax.tick_params(which="major", length=5, width=1.0, direction='in')


        ax.set_ylim(0.55, 1.0)
 

        ax.legend(
            title="Tool",
            loc="upper left",
            bbox_to_anchor=(1.02, 1),
            frameon=True
        )
        sns.despine(ax=ax)

        out_name = sanitize_filename(stat)
        fig.savefig(f"Figures/{chr_name}/{x_axis}_{out_name}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def dotplots(df: pd.DataFrame, metrics: list[str], zoom: int, chr_name: str):
    """reates error-group point plots using mean values and confidence intervals

    :param df: data
    :param metrics: metrics to plot
    :param zoom: lowest values on y-axis
    """
    coverages = df.loc[:, 'Coverage'].unique()
    markers = ['o', 's', 'D', '^']

    for stat in metrics:

        _, ax = plt.subplots(figsize=(8, 5))
        for cov, style in zip(coverages, markers):

            sns.pointplot(data=df[df["Coverage"] == cov],
                            x="Error Group",
                            y=stat,
                            hue="Tool",
                            estimator="mean",
                            capsize=0.05,
                            dodge=0.4,
                            marker=style,
                            errorbar=None,
                            linestyles="none",
                            palette=["#4477AA", "#EE6677", "#228833"],
                            markersize=3,
                            legend=(cov == coverages[0]),
                            err_kws={"color": "black", "linewidth": 1},
                            ax=ax,
                        )
            sns.pointplot()
            sns.despine()
            ax.set_ylim(zoom, 1.0)
            ax.minorticks_on()
            # for line in ax.lines:
            #     line.set_clip_on(False)
            ax.tick_params(which="minor", axis='y', length=3, width=0.8, color="gray", direction='in')
            ax.tick_params(axis='x', which='minor', bottom=False, top=False)
            ax.tick_params(which="major", length=5, width=1.0, direction='in')

        tool_handles, tool_labels = ax.get_legend_handles_labels()


        cov_handles = [
            plt.Line2D([], [], marker=m, color="gray", linestyle="None", label=str(c))
            for c, m in zip(coverages, markers)
        ]
        coverage_handle = ax.legend(
            handles=cov_handles,
            title="Coverage",
            loc="upper left",
            bbox_to_anchor=(1.02, 0.75))
        tool_leg = ax.legend(handles=tool_handles,labels=tool_labels,
                  title="Tool", loc="upper left",
                  bbox_to_anchor=(1.02, 1))
        ax.add_artist(coverage_handle)
        ax.margins(y=0.15, x=0.15)
        # plt.tight_layout()
        plt.savefig(f'Figures/{chr_name}/Error_Group_{zoom}_{stat}.png', 
                    bbox_inches='tight',
                    bbox_extra_artists=(coverage_handle, tool_leg))
        plt.close()


def assign_pairs(min: float, max: float, error_list: list[list[float, float]]):
    """labels min/max error-rate pairs as Q1 through QN. Where N is 
    the number of error pairs. 

    :param min: minimum error in row
    :param max: maximium error in row
    :param error_list: list of error pairs
    :return: assign error pair
    """

    for i, pair in enumerate(error_list):
        if min == pair[0] and max == pair[1]:
            return f'Q{i + 1}'

    return None


def lineplots(df: pd.DataFrame, metrics: list[str], chr_name: str):
    """plots resource metrics against coverage.

    :param df: data
    :param metrics: metrics to plot
    """

    for stat in metrics:
        fig, ax = plt.subplots(figsize=(8, 5))
        sns.lineplot(
        data=df,
        x="Coverage",
        y=stat,
        hue="Tool",
        marker="o",
        palette=["#4477AA", "#EE6677", "#228833"],
        ax=ax)
   

        # ax.set_xticks(cov_ticks)
        ax.set_xlabel('Coverage')
        ax.set_ylabel(f"{stat.replace('_', ' ')}")
        ax.set_title(f"{stat.replace('_', ' ')} across Coverage")
        ax.minorticks_on()
        ax.tick_params(which="minor", axis='y', length=3, width=0.8, color="gray", direction='in')
        ax.tick_params(axis='x', which='minor', bottom=False, top=False)
        ax.tick_params(which="major", length=5, width=1.0, direction='in')
        ax.set_xticks([10, 20, 30, 40])


 

        ax.legend(
            title="Tool",
            loc="upper left",
            bbox_to_anchor=(1.02, 1),
            frameon=True
        )
        sns.despine(ax=ax)

        out_name = sanitize_filename(stat)
        fig.savefig(f"Figures/{chr_name}/{out_name}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def main():

    # load df, change to whatever results you want to analyze
    df = pd.read_csv("Results/results.csv")
    os.makedirs("Figures", exist_ok=True)

    # define error pairs
    error_pairs = (
                df[["Min_err", "Max_err"]]
                .drop_duplicates()
                .sort_values(["Min_err", "Max_err"])
                .to_numpy()
                .tolist()
            )

    # create new metrics 
    df["Time (mins)"] = df["Time"].apply(to_minutes) # convert time to float 
    df["Max RSS (GB)"] = df["Memory"] / 1024 / 1024 # find memory in Gigabytes
    df['Error Group'] = df.apply(
        lambda row: assign_pairs(row['Min_err'], row['Max_err'], error_pairs),
        axis=1
    ) # assign error groups

    # define metrics
    rate_metrics = [
        "Precision",
        "Sensitivity",
        "F-measure",
        "Indel-Precision",
        "Indel-Sensitivity",
        "Indel-F-measure",
        "Non-Indel-Precision",
        "Non-Indel-Sensitivity",
        "Non-Indel-F-measure",
    ]
    resource_metrics = ["Time (mins)", "Max RSS (GB)"]

    # create list of all chromosomes experiment used
    chromosomes = df.loc[:, 'Chromosome'].unique().tolist()

    # for each chromosome output figures
    for chr_n in chromosomes:
        os.makedirs(f'Figures/{chr_n}', exist_ok=True)
        chr_df= df[df['Chromosome'] == chr_n]


        dotplots(chr_df, rate_metrics, 0.95, chr_n) # zoomed in dotplots
        dotplots(chr_df, rate_metrics, 0.55, chr_n) # zoomed out dotplots
        lineplots(chr_df, resource_metrics, chr_n) # resource per coverage
        boxplots(chr_df, 'Coverage', rate_metrics, chr_n) # boxplots ignoring error groups


if __name__ == '__main__':
    main()
