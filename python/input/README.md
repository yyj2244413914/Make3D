# 多图重建输入图片集

把要做「多图 3D 重建」的照片放在这里（同一场景、两两有重叠，建议 3 张以上，
**拍摄时绕场景转一点角度**），文件名按拍摄顺序命名：

```
input/
├── 01.jpg
├── 02.jpg
├── 03.jpg
└── ...
```

然后运行：

```bash
cd ..（到 python 目录）
python multi3d.py input -o output/多图
```

（`python multi3d.py` 不带参数时也默认读这个文件夹。）
