#!/usr/bin/env python3
"""
阿蘇山 熱活動解析ツール
Landsat 8/9 の熱赤外バンド（ST_B10）を使って地表面温度を可視化する。

使い方:
  python landsat_aso_analyzer.py
  python landsat_aso_analyzer.py --date 2016-10-01 --date 2024-06-01  # 比較モード
  python landsat_aso_analyzer.py --lat 32.8846 --lon 131.1043         # 座標変更
  python landsat_aso_analyzer.py --cloud 20 --anomaly-threshold 5     # 感度調整
"""

import argparse
import sys
import numpy as np
import rasterio
from rasterio.vrt import WarpedVRT
import pystac_client
import planetary_computer
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from datetime import datetime, timedelta
from pathlib import Path


# ── 定数 ──────────────────────────────────────────────
ASO_LON = 131.1043   # 阿蘇山中岳火口（デフォルト座標）
ASO_LAT = 32.8846
BBOX_HALF = 0.08     # 検索範囲の半径（約9km）

# Landsat C2 L2 スケール係数
ST_SCALE  = 0.00341802
ST_OFFSET = 149.0


# ── 温度変換 ────────────────────────────────────────────
def dn_to_celsius(raw: np.ndarray) -> np.ndarray:
    """Landsat ST_B10 のDN値 → 摂氏温度"""
    kelvin = raw.astype(float) * ST_SCALE + ST_OFFSET
    return kelvin - 273.15


# ── データ取得 ──────────────────────────────────────────
def search_landsat(lon: float, lat: float, target_date: str, cloud_max: float):
    """
    指定日付の前後30日でLandsatシーンを検索して最良1件を返す。
    雲量が低く、指定日に最も近いものを優先する。
    """
    catalog = pystac_client.Client.open(
        "https://planetarycomputer.microsoft.com/api/stac/v1",
        modifier=planetary_computer.sign_inplace,
    )

    dt = datetime.strptime(target_date, "%Y-%m-%d")
    date_from = (dt - timedelta(days=30)).strftime("%Y-%m-%d")
    date_to   = (dt + timedelta(days=30)).strftime("%Y-%m-%d")
    bbox = [lon - BBOX_HALF, lat - BBOX_HALF, lon + BBOX_HALF, lat + BBOX_HALF]

    search = catalog.search(
        collections=["landsat-c2-l2"],
        bbox=bbox,
        datetime=f"{date_from}/{date_to}",
        query={
            "eo:cloud_cover": {"lt": cloud_max},
            "platform": {"in": ["landsat-8", "landsat-9"]},
        },
    )

    items = list(search.items())
    if not items:
        return None, bbox

    # 指定日に最も近いシーンを選ぶ
    items.sort(key=lambda i: abs((i.datetime.replace(tzinfo=None) - dt).days))
    return items[0], bbox


def fetch_band(href: str, bbox: list, band_name: str) -> np.ndarray:
    """GeoTIFFからbbox範囲を部分ダウンロードしてndarrayで返す"""
    print(f"  [{band_name}] 取得中 ...", end=" ", flush=True)
    with rasterio.open(href) as src:
        with WarpedVRT(src, crs="EPSG:4326") as vrt:
            window = vrt.window(*bbox)
            data = vrt.read(1, window=window)
    print("完了")
    return data


# ── 解析 ────────────────────────────────────────────────
def detect_anomaly(temp: np.ndarray, threshold_sigma: float) -> np.ndarray:
    """
    平均からthreshold_sigma倍のσを超えるピクセルを熱異常として検出。
    火口付近の局所的な高温域を浮かび上がらせる。
    """
    valid = temp[temp > -50]   # 無効値（雲・欠損）を除外
    mean  = valid.mean()
    sigma = valid.std()
    return temp > (mean + threshold_sigma * sigma)


def build_rgb(item, bbox: list) -> np.ndarray | None:
    """RGB（トゥルーカラー）画像を構築。バンドが取れない場合はNoneを返す"""
    try:
        r = fetch_band(item.assets["red"].href,   bbox, "SR_B4(R)")
        g = fetch_band(item.assets["green"].href, bbox, "SR_B3(G)")
        b = fetch_band(item.assets["blue"].href,  bbox, "SR_B2(B)")

        def stretch(band):
            p2, p98 = np.percentile(band[band > 0], [2, 98])
            return np.clip((band - p2) / (p98 - p2), 0, 1)

        return np.dstack([stretch(r), stretch(g), stretch(b)])
    except Exception as e:
        print(f"  RGB取得スキップ: {e}")
        return None


# ── 可視化 ──────────────────────────────────────────────
def make_figure_single(temp: np.ndarray, anomaly: np.ndarray,
                        rgb, date_str: str, output_path: str):
    """1シーン分の結果を出力（左: RGB、右: 温度マップ）"""
    has_rgb = rgb is not None

    fig = plt.figure(figsize=(14 if has_rgb else 7, 6))
    fig.suptitle(f"Aso Volcano Thermal Analysis  |  {date_str}", fontsize=14, y=1.01)

    if has_rgb:
        ax_rgb  = fig.add_subplot(1, 2, 1)
        ax_temp = fig.add_subplot(1, 2, 2)
        ax_rgb.imshow(rgb)
        ax_rgb.set_title("True Color (Landsat)")
        ax_rgb.axis("off")
    else:
        ax_temp = fig.add_subplot(1, 1, 1)

    im = ax_temp.imshow(temp, cmap="inferno", vmin=0, vmax=60)
    ax_temp.contour(anomaly, levels=[0.5], colors="cyan", linewidths=1.2)
    ax_temp.set_title("Land Surface Temperature [°C]  (cyan = thermal anomaly)")
    ax_temp.axis("off")
    plt.colorbar(im, ax=ax_temp, label="Temp (°C)", fraction=0.046)

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"→ 保存: {output_path}")


def make_figure_compare(results: list, output_path: str):
    """複数シーンの温度マップを横並びで比較"""
    n = len(results)
    fig, axes = plt.subplots(1, n, figsize=(7 * n, 6))
    fig.suptitle("Aso Volcano Thermal Comparison", fontsize=14)

    if n == 1:
        axes = [axes]

    for ax, (date_str, temp, anomaly) in zip(axes, results):
        im = ax.imshow(temp, cmap="inferno", vmin=0, vmax=60)
        ax.contour(anomaly, levels=[0.5], colors="cyan", linewidths=1.2)
        ax.set_title(date_str)
        ax.axis("off")
        plt.colorbar(im, ax=ax, label="Temp (°C)", fraction=0.046)

        # 数値アノテーション（暗い画像でも情報が読めるように）
        valid = temp[temp > -50]
        t_max = valid.max()
        n_anom = anomaly.sum()
        ax.text(0.03, 0.97, f"Max: {t_max:.1f}°C\nAnomaly: {n_anom}px",
                transform=ax.transAxes, fontsize=8, color="white",
                verticalalignment="top",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="black", alpha=0.6))

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"→ 保存: {output_path}")


# ── メイン ──────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(description="阿蘇山 熱活動解析（Landsat 8/9）")
    parser.add_argument("--date", action="append", default=[],
                        metavar="YYYY-MM-DD",
                        help="解析する日付（複数指定で比較モード）")
    parser.add_argument("--lon", type=float, default=ASO_LON, help="経度")
    parser.add_argument("--lat", type=float, default=ASO_LAT, help="緯度")
    parser.add_argument("--cloud", type=float, default=15.0, help="最大雲量(%%)")
    parser.add_argument("--anomaly-threshold", type=float, default=3.0,
                        help="熱異常とみなすσ倍数（デフォルト: 3.0）")
    parser.add_argument("--no-rgb", action="store_true", help="RGB取得をスキップ")
    parser.add_argument("-o", "--output", type=str, default="aso_thermal",
                        help="出力ファイル名のプレフィックス")
    args = parser.parse_args()

    # 日付未指定なら直近を使う
    dates = args.date if args.date else [datetime.now().strftime("%Y-%m-%d")]

    compare_results = []

    for target_date in dates:
        print(f"\n=== {target_date} の解析 ===")

        item, bbox = search_landsat(args.lon, args.lat, target_date, args.cloud)
        if item is None:
            print(f"  データが見つかりませんでした（雲量{args.cloud}%以下）")
            continue

        actual_date = item.datetime.strftime("%Y-%m-%d")
        print(f"  使用シーン: {actual_date}  "
              f"(雲量: {item.properties['eo:cloud_cover']:.1f}%  "
              f"衛星: {item.properties['platform']})")

        # 熱赤外バンドの取得と温度変換
        raw_thermal = fetch_band(item.assets["lwir11"].href, bbox, "ST_B10")
        temp = dn_to_celsius(raw_thermal)

        # 熱異常検出
        anomaly = detect_anomaly(temp, args.anomaly_threshold)
        n_anomaly = anomaly.sum()
        anomaly_ratio = n_anomaly / temp.size * 100
        t_max = temp[temp > -50].max()
        t_mean = temp[temp > -50].mean()

        print(f"  温度 最大: {t_max:.1f}°C  平均: {t_mean:.1f}°C")
        print(f"  熱異常ピクセル: {n_anomaly}px ({anomaly_ratio:.1f}%)")

        compare_results.append((actual_date, temp, anomaly))

        # 単体出力
        rgb = None if args.no_rgb else build_rgb(item, bbox)
        out = f"{args.output}_{actual_date}.png"
        make_figure_single(temp, anomaly, rgb, actual_date, out)

    # 比較モード（2件以上）
    if len(compare_results) >= 2:
        compare_out = f"{args.output}_compare.png"
        print(f"\n=== 比較画像を生成 ===")
        make_figure_compare(compare_results, compare_out)


if __name__ == "__main__":
    main()
