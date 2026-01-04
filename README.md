# Satellite Cluster Connectivity Analyzer

分析卫星集群（NORAD ID 63982-63993）的联通性，使用图论方法构建最小生成树拓扑。

## 功能

- 从 CelesTrak 自动获取 TLE 数据
- 计算卫星 ECEF 坐标位置
- 构建欧几里得距离矩阵
- 基于距离阈值 (200-2000 km) 分析联通性
- 使用 NetworkX 进行图论分析
- 生成最小生成树 (MST) 可视化

## 安装

```bash
pip install -r requirements.txt
```

## 使用

```bash
# 分析当前时刻
python satellite_connectivity.py

# 分析 N 小时后
python satellite_connectivity.py -t 2

# 查看帮助
python satellite_connectivity.py --help
```

## 输出

- 控制台：距离矩阵、联通子图、集群分析
- 图片：`satellite_mst.png` - 联通图与 MST 可视化

## License

MIT
