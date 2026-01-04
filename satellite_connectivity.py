#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
卫星集群联通性分析脚本
分析 NORAD ID 63982-63993 的卫星集群联通性

功能：
1. 从 CelesTrak 加载 TLE 数据
2. 计算 ECEF 坐标系下的卫星位置
3. 构建欧几里得距离矩阵
4. 基于距离阈值构建联通图
5. 分析联通子图（集群）
"""

import sys
import io

# Fix Windows console encoding for Unicode output
if sys.platform == 'win32':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding='utf-8', errors='replace')

import numpy as np
import networkx as nx
import argparse
import matplotlib.pyplot as plt
from datetime import datetime, timezone, timedelta
from skyfield.api import load, EarthSatellite
from skyfield.sgp4lib import EarthSatellite as SGP4Satellite
import urllib.request
import ssl
from typing import List, Dict, Tuple, Optional


# ========== 配置参数 ==========
NORAD_IDS = list(range(63982, 63994))  # 63982 到 63993
MIN_DISTANCE_KM = 200.0   # 最小连接距离 (km)
MAX_DISTANCE_KM = 2000.0  # 最大连接距离 (km)
TLE_BASE_URL = "https://celestrak.org/NORAD/elements/gp.php?CATNR={}&FORMAT=tle"


def fetch_tle_for_satellite(norad_id: int) -> Optional[str]:
    """从 CelesTrak 获取单颗卫星的 TLE 数据"""
    url = TLE_BASE_URL.format(norad_id)
    
    # 创建 SSL 上下文（处理证书问题）
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, context=ctx, timeout=30) as response:
            data = response.read().decode('utf-8').strip()
        
        # 检查是否返回有效数据
        if data and not data.startswith('No GP') and len(data) > 50:
            return data
        return None
    except Exception as e:
        print(f"  获取 NORAD {norad_id} 失败: {e}")
        return None


def fetch_all_satellites_tle(norad_ids: List[int]) -> Dict[int, EarthSatellite]:
    """获取所有指定卫星的 TLE 数据"""
    print(f"正在从 CelesTrak 获取 {len(norad_ids)} 颗卫星的 TLE 数据...")
    
    ts = load.timescale()
    satellites = {}
    
    for norad_id in norad_ids:
        tle_data = fetch_tle_for_satellite(norad_id)
        
        if tle_data:
            lines = tle_data.strip().split('\n')
            if len(lines) >= 3:
                name_line = lines[0].strip()
                line1 = lines[1].strip()
                line2 = lines[2].strip()
                
                try:
                    sat = EarthSatellite(line1, line2, name_line, ts)
                    satellites[norad_id] = sat
                    print(f"  ✓ 找到卫星: {name_line.strip()} (NORAD {norad_id})")
                except Exception as e:
                    print(f"  ✗ 解析 NORAD {norad_id} 失败: {e}")
            elif len(lines) == 2:
                # 两行 TLE (无名称)
                line1 = lines[0].strip()
                line2 = lines[1].strip()
                try:
                    sat = EarthSatellite(line1, line2, f"SAT-{norad_id}", ts)
                    satellites[norad_id] = sat
                    print(f"  ✓ 找到卫星: SAT-{norad_id} (NORAD {norad_id})")
                except Exception as e:
                    print(f"  ✗ 解析 NORAD {norad_id} 失败: {e}")
        else:
            print(f"  ✗ 未找到 NORAD {norad_id}")
    
    return satellites


def get_ecef_position(satellite: EarthSatellite, time) -> np.ndarray:
    """
    计算卫星在 ECEF 坐标系下的位置 (km)
    
    ECEF (Earth-Centered, Earth-Fixed) 是地心地固坐标系
    对于距离计算，使用 GCRS（地心天球参考系）即可，
    因为卫星间距离在两个坐标系中相同。
    """
    geocentric = satellite.at(time)
    # 获取位置向量 (km) - GCRS 坐标系
    position = geocentric.position.km
    return np.array(position)


def compute_distance_matrix(positions: Dict[int, np.ndarray]) -> Tuple[np.ndarray, List[int]]:
    """
    计算卫星两两之间的欧几里得距离矩阵
    
    返回：距离矩阵 (N x N) 和 NORAD ID 列表
    """
    norad_ids = sorted(positions.keys())
    n = len(norad_ids)
    
    distance_matrix = np.zeros((n, n))
    
    for i, id1 in enumerate(norad_ids):
        for j, id2 in enumerate(norad_ids):
            if i < j:
                dist = np.linalg.norm(positions[id1] - positions[id2])
                distance_matrix[i, j] = dist
                distance_matrix[j, i] = dist
    
    return distance_matrix, norad_ids


def build_connectivity_graph(
    distance_matrix: np.ndarray, 
    norad_ids: List[int],
    min_dist: float = MIN_DISTANCE_KM,
    max_dist: float = MAX_DISTANCE_KM
) -> nx.Graph:
    """
    基于距离阈值构建联通图
    
    边连接条件：min_dist <= distance <= max_dist
    """
    G = nx.Graph()
    
    # 添加所有卫星节点
    for norad_id in norad_ids:
        G.add_node(norad_id)
    
    # 根据距离条件添加边
    n = len(norad_ids)
    for i in range(n):
        for j in range(i + 1, n):
            dist = distance_matrix[i, j]
            if min_dist <= dist <= max_dist:
                G.add_edge(norad_ids[i], norad_ids[j], weight=dist)
    
    return G


def analyze_clusters(G: nx.Graph) -> List[set]:
    """分析联通子图（集群）"""
    clusters = list(nx.connected_components(G))
    return clusters


def build_full_graph(
    distance_matrix: np.ndarray, 
    norad_ids: List[int]
) -> nx.Graph:
    """
    构建完全图（所有节点全连接）
    用于计算最小生成树
    """
    G = nx.Graph()
    
    for norad_id in norad_ids:
        G.add_node(norad_id)
    
    n = len(norad_ids)
    for i in range(n):
        for j in range(i + 1, n):
            dist = distance_matrix[i, j]
            G.add_edge(norad_ids[i], norad_ids[j], weight=dist)
    
    return G


def visualize_mst(
    distance_matrix: np.ndarray,
    norad_ids: List[int],
    satellites: Dict[int, EarthSatellite],
    connectivity_graph: nx.Graph,
    analysis_time: datetime,
    output_file: str = "satellite_mst.png"
):
    """
    生成最小生成树拓扑可视化图
    
    包含：
    1. 所有卫星节点
    2. MST 边（红色粗线，显示距离）
    3. 联通图边（蓝色细线）
    """
    # 构建完全图并计算 MST
    full_graph = build_full_graph(distance_matrix, norad_ids)
    mst = nx.minimum_spanning_tree(full_graph)
    
    # 创建图形
    fig, axes = plt.subplots(1, 2, figsize=(16, 8))
    
    # 使用 spring 布局（基于力导向算法）
    pos = nx.spring_layout(full_graph, seed=42, k=2)
    
    # ========== 子图1: 联通图 ==========
    ax1 = axes[0]
    ax1.set_title(f'联通图 (200-2000 km)\n{analysis_time.strftime("%Y-%m-%d %H:%M:%S UTC")}', 
                  fontsize=12, fontweight='bold')
    
    # 绘制联通图的边
    if connectivity_graph.number_of_edges() > 0:
        nx.draw_networkx_edges(connectivity_graph, pos, ax=ax1, 
                               edge_color='#3498db', width=2, alpha=0.7)
        # 边标签
        edge_labels = {(u, v): f"{d['weight']:.0f}" 
                       for u, v, d in connectivity_graph.edges(data=True)}
        nx.draw_networkx_edge_labels(connectivity_graph, pos, edge_labels, 
                                     ax=ax1, font_size=8, font_color='#2980b9')
    
    # 绘制节点
    node_colors = []
    for nid in connectivity_graph.nodes():
        if connectivity_graph.degree(nid) == 0:
            node_colors.append('#e74c3c')  # 孤立节点 - 红色
        else:
            node_colors.append('#2ecc71')  # 连接节点 - 绿色
    
    nx.draw_networkx_nodes(connectivity_graph, pos, ax=ax1,
                           node_color=node_colors, node_size=600, alpha=0.9)
    
    # 节点标签（使用卫星名称后缀）
    labels = {nid: satellites[nid].name.split()[-1] if nid in satellites 
              else str(nid) for nid in norad_ids}
    nx.draw_networkx_labels(connectivity_graph, pos, labels, ax=ax1, 
                            font_size=9, font_weight='bold')
    
    ax1.set_axis_off()
    
    # 添加图例
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], color='#3498db', linewidth=2, label='联通边 (200-2000km)'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#2ecc71', 
               markersize=10, label='联通节点'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#e74c3c', 
               markersize=10, label='孤立节点'),
    ]
    ax1.legend(handles=legend_elements, loc='upper left', fontsize=9)
    
    # ========== 子图2: 最小生成树 ==========
    ax2 = axes[1]
    ax2.set_title(f'最小生成树 (MST)\n总距离: {sum(d["weight"] for _, _, d in mst.edges(data=True)):.0f} km', 
                  fontsize=12, fontweight='bold')
    
    # 绘制 MST 边
    nx.draw_networkx_edges(mst, pos, ax=ax2, 
                           edge_color='#e74c3c', width=3, alpha=0.8)
    
    # MST 边标签
    mst_edge_labels = {(u, v): f"{d['weight']:.0f}" 
                       for u, v, d in mst.edges(data=True)}
    nx.draw_networkx_edge_labels(mst, pos, mst_edge_labels, 
                                 ax=ax2, font_size=8, font_color='#c0392b')
    
    # 绘制节点
    nx.draw_networkx_nodes(mst, pos, ax=ax2,
                           node_color='#9b59b6', node_size=600, alpha=0.9)
    nx.draw_networkx_labels(mst, pos, labels, ax=ax2, 
                            font_size=9, font_weight='bold', font_color='white')
    
    ax2.set_axis_off()
    
    # MST 图例
    mst_legend = [
        Line2D([0], [0], color='#e74c3c', linewidth=3, label='MST 边'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#9b59b6', 
               markersize=10, label='卫星节点'),
    ]
    ax2.legend(handles=mst_legend, loc='upper left', fontsize=9)
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150, bbox_inches='tight', 
                facecolor='white', edgecolor='none')
    plt.close()
    
    print(f"\n📊 MST 拓扑图已保存: {output_file}")
    
    # 打印 MST 信息
    print("\n" + "-" * 80)
    print("🌲 最小生成树 (MST) 分析")
    print("-" * 80)
    
    mst_edges = sorted(mst.edges(data=True), key=lambda x: x[2]['weight'])
    total_weight = sum(d['weight'] for _, _, d in mst_edges)
    
    print(f"  MST 边数: {mst.number_of_edges()} (节点数 - 1 = {len(norad_ids) - 1})")
    print(f"  MST 总距离: {total_weight:.1f} km")
    print(f"\n  MST 边列表 (按距离排序):")
    
    for u, v, data in mst_edges:
        name_u = satellites[u].name.split()[-1] if u in satellites else str(u)
        name_v = satellites[v].name.split()[-1] if v in satellites else str(v)
        print(f"    {name_u} <---> {name_v}: {data['weight']:.1f} km")
    
    return mst


def print_distance_matrix(distance_matrix: np.ndarray, norad_ids: List[int]):
    """打印距离矩阵"""
    print("\n" + "=" * 80)
    print("📊 卫星距离矩阵 (km)")
    print("=" * 80)
    
    # 打印表头
    header = "        " + "".join([f"{id:>10}" for id in norad_ids])
    print(header)
    print("-" * len(header))
    
    for i, id1 in enumerate(norad_ids):
        row = f"{id1:>7} "
        for j in range(len(norad_ids)):
            if i == j:
                row += f"{'---':>10}"
            else:
                row += f"{distance_matrix[i, j]:>10.1f}"
        print(row)


def print_analysis_results(
    satellites: Dict[int, EarthSatellite],
    positions: Dict[int, np.ndarray],
    distance_matrix: np.ndarray,
    norad_ids: List[int],
    G: nx.Graph,
    clusters: List[set],
    analysis_time: datetime
):
    """打印完整分析结果"""
    
    print("\n" + "=" * 80)
    print("🛰️  卫星集群联通性分析报告")
    print("=" * 80)
    
    print(f"\n⏰ 分析时刻: {analysis_time.isoformat()}")
    print(f"📡 分析卫星: NORAD ID {min(norad_ids)} - {max(norad_ids)}")
    print(f"🔗 连接条件: {MIN_DISTANCE_KM} km ≤ 距离 ≤ {MAX_DISTANCE_KM} km")
    
    # 卫星位置信息
    print("\n" + "-" * 80)
    print("📍 卫星 ECEF 位置 (km)")
    print("-" * 80)
    print(f"{'NORAD ID':>10}  {'X':>15}  {'Y':>15}  {'Z':>15}  {'卫星名称'}")
    print("-" * 80)
    
    for norad_id in norad_ids:
        pos = positions[norad_id]
        name = satellites[norad_id].name if norad_id in satellites else "Unknown"
        print(f"{norad_id:>10}  {pos[0]:>15.3f}  {pos[1]:>15.3f}  {pos[2]:>15.3f}  {name}")
    
    # 距离矩阵
    print_distance_matrix(distance_matrix, norad_ids)
    
    # 图的边信息
    print("\n" + "-" * 80)
    print("🔗 连接边 (满足距离条件)")
    print("-" * 80)
    
    edges = list(G.edges(data=True))
    if edges:
        print(f"共有 {len(edges)} 条边:")
        for u, v, data in sorted(edges, key=lambda x: x[2]['weight']):
            print(f"  {u} <---> {v}  距离: {data['weight']:.1f} km")
    else:
        print("  无满足条件的连接边")
    
    # 集群分析
    print("\n" + "-" * 80)
    print("🌐 联通子图分析")
    print("-" * 80)
    
    print(f"\n总集群数量: {len(clusters)}")
    
    for i, cluster in enumerate(sorted(clusters, key=len, reverse=True), 1):
        sorted_cluster = sorted(cluster)
        print(f"\n  集群 {i}: ({len(cluster)} 颗卫星)")
        print(f"    成员: {sorted_cluster}")
        
        # 打印集群内的卫星名称
        names = [satellites[nid].name for nid in sorted_cluster if nid in satellites]
        if names:
            print(f"    名称: {names}")
    
    # 稳定集群分析
    print("\n" + "-" * 80)
    print("📈 稳定集群分析")
    print("-" * 80)
    
    total_satellites = len(norad_ids)
    largest_cluster = max(clusters, key=len) if clusters else set()
    largest_ratio = len(largest_cluster) / total_satellites if total_satellites > 0 else 0
    
    if len(largest_cluster) == total_satellites:
        print("\n✅ 存在覆盖全组的稳定集群!")
        print(f"   所有 {total_satellites} 颗卫星形成单一联通网络")
    else:
        print(f"\n⚠️  不存在覆盖全组的稳定集群")
        print(f"   最大集群覆盖率: {largest_ratio:.1%} ({len(largest_cluster)}/{total_satellites})")
        
        # 孤立节点分析
        isolated = [n for n in G.nodes() if G.degree(n) == 0]
        if isolated:
            print(f"\n   孤立卫星 (无连接): {sorted(isolated)}")
    
    # 图论统计
    print("\n" + "-" * 80)
    print("📊 图论统计")
    print("-" * 80)
    print(f"  节点数: {G.number_of_nodes()}")
    print(f"  边数: {G.number_of_edges()}")
    print(f"  平均度: {2 * G.number_of_edges() / G.number_of_nodes():.2f}" if G.number_of_nodes() > 0 else "  平均度: N/A")
    
    if G.number_of_edges() > 0:
        weights = [d['weight'] for _, _, d in G.edges(data=True)]
        print(f"  最短边: {min(weights):.1f} km")
        print(f"  最长边: {max(weights):.1f} km")
        print(f"  平均边长: {np.mean(weights):.1f} km")


def parse_args():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(
        description='卫星集群联通性分析脚本',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
示例:
  python satellite_connectivity.py              # 分析当前时刻
  python satellite_connectivity.py -t 1         # 分析 1 小时后
  python satellite_connectivity.py -t 2.5       # 分析 2.5 小时后
  python satellite_connectivity.py --hours -1   # 分析 1 小时前
        '''
    )
    parser.add_argument(
        '-t', '--hours',
        type=float,
        default=0.0,
        help='时间偏移量（小时）。正值表示未来，负值表示过去。默认: 0（当前时刻）'
    )
    return parser.parse_args()


def main():
    """主函数"""
    # 解析命令行参数
    args = parse_args()
    hours_offset = args.hours
    
    print("🚀 卫星集群联通性分析")
    print("=" * 80)
    
    # 设置分析时刻
    ts = load.timescale()
    # 使用当前时刻 + 偏移量
    now = datetime.now(timezone.utc)
    target_time = now + timedelta(hours=hours_offset)
    t = ts.from_datetime(target_time)
    
    # 显示时间信息
    if hours_offset == 0:
        print(f"分析时刻: {target_time.isoformat()} (当前时刻)")
    elif hours_offset > 0:
        print(f"分析时刻: {target_time.isoformat()} (+{hours_offset}h 后)")
    else:
        print(f"分析时刻: {target_time.isoformat()} ({hours_offset}h 前)")
    
    print(f"目标卫星: NORAD ID {NORAD_IDS[0]} - {NORAD_IDS[-1]}")
    
    # 获取 TLE 数据
    satellites = fetch_all_satellites_tle(NORAD_IDS)
    
    if not satellites:
        print("\n❌ 未找到指定的卫星")
        print("可能原因：")
        print("  1. NORAD ID 不正确")
        print("  2. 网络连接问题")
        print("  3. CelesTrak 服务暂时不可用")
        return
    
    print(f"\n共找到 {len(satellites)} 颗卫星")
    
    # 计算 ECEF 位置
    print("\n正在计算卫星 ECEF 位置...")
    positions = {}
    for norad_id, sat in satellites.items():
        pos = get_ecef_position(sat, t)
        positions[norad_id] = pos
    
    # 计算距离矩阵
    print("正在计算距离矩阵...")
    distance_matrix, norad_ids = compute_distance_matrix(positions)
    
    # 构建联通图
    print("正在构建联通图...")
    G = build_connectivity_graph(distance_matrix, norad_ids)
    
    # 分析集群
    print("正在分析联通子图...")
    clusters = analyze_clusters(G)
    
    # 输出结果
    print_analysis_results(
        satellites, positions, distance_matrix, norad_ids,
        G, clusters, target_time
    )
    
    # 生成 MST 可视化
    print("\n正在生成 MST 拓扑图...")
    visualize_mst(
        distance_matrix, norad_ids, satellites, G, target_time,
        output_file="satellite_mst.png"
    )
    
    print("\n" + "=" * 80)
    print("分析完成!")
    print("=" * 80)


if __name__ == "__main__":
    main()
