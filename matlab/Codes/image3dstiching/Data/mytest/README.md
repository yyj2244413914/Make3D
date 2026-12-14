# mytest 数据集目录（官方多图入口的数据结构）

按官方约定，这里需要：

```
mytest/
├── jpg/           原图（img1.jpg, img2.jpg ...，两两有重叠）
├── pgm/           灰度图（可选，sift/vlutil 用）
├── surf/          每张图的 SURF 特征（*.surf / *.surfDense）
├── info/          GPS/IMU（kml/ubx）与标定（cams/pts/calib）
└── data/ModelStatus/   中间状态（自动生成）
```

试跑：把两张有重叠的照片命名为 img1.jpg、img2.jpg 放进 jpg/，
然后运行 try_multi.m。
