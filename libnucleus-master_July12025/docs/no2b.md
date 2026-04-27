# 关于NO2B三体力

最初的打算是如下实现
```c++
// 三体矩阵元 no2b
// 第一层指标：两体channel index
// 第二层指标：收缩的单粒子channel index
// 第三层为 (a, b, c, d, e, f) 指标与对应的矩阵元
std::vector<std::vector<std::vector<std::pair<uint64_t, double>>>> ch_vno2b;

// 三体矩阵元 no1b
// 前三层指标为三组单粒子 channel index
std::vector<std::vector<std::vector<std::vector<std::pair<uint64_t, double>>>>> ch_vno1b;
```

不过大空间三体力似乎有点太占内存了。考虑到IMSRG用的也是float，我们也用float吧。

> 不过IMSRG的实现也有点问题，在Emax = 14, E3max = 14，申请了200G的指标，存储指标的`vector`就有11G
> ```
> Begin AllocateNO2B() with E3max = 24 norbits = 240
> allocated 10056799625 NO2B three body matrix elements 38363.6 MB
> allocated 510110513 vectors 11675.5 MB
> allocated 30713899255 indices 234328 MB
> ```

原来没仔细思考，给每个单粒子轨道在one-body channel内的标号留了`8`bit。仔细想想，单粒子channel，是`l,j,t_z`相等的所有轨道，区别只有`n`不同。那么对于`N = 14`来说，也就只有`8`条轨道而已，`3`bit就够了。

难点在于，两体channel的大小可能是多少，这个不好估计，不过可以实测一下。
```c++
auto ho = HarmonicOscillator(16);
for (int E = 14; E <= 20; ++E)
{
    auto basis = ho.make_ho_basis(E);
    std::size_t max_size = 0;
    for (int idx = 0; idx < basis.j1b_channel_number(); ++idx)
    {
        max_size = std::max(max_size, basis.j1b_channel(idx).size());
    }
    std::cout << "Emax = " << E << ", max size1 = " << max_size;
    max_size = 0;
    for (int idx = 0; idx < basis.j2b_channel_number(); ++idx)
    {
        max_size = std::max(max_size, basis.j2b_channel(idx).size());
    }
    std::cout << ", max size2 = " << max_size << std::endl;
}
```
结果是

| Emax | 1b max size | 2b max size |
| ---- | ----------- | ----------- |
| 14   | 8           | 4234        |
| 15   | 8           | 5413        |
| 16   | 9           | 6795        |
| 17   | 9           | 8445        |
| 18   | 10          | 10370       |
| 19   | 10          | 12594       |
| 20   | 11          | 15187       |

由于`2^12 = 4096, 2^13=8192`，想要把两体情况限制在`uint32_t`只能，我们最多只能支持到`Emax = 15`，两体部分用`13`bit，单体部分用`3`bit。

## T表象

不过，绞尽脑汁也只是压缩了一半，可能还是得用T表象才比较合理。对于NO2B来说，第三对指标是相对独立的，需要用的指标数目是一样多的。
而两体channel的大小如下。我们最多可以做到`Emax = 16`，两体`12`bit，单体`4`bit。

| Emax | ch2b max size |
| ---- | ------------- |
| 12   | 1269          |
| 13   | 1674          |
| 14   | 2156          |
| 15   | 2752          |
| 16   | 3450          |
| 17   | 4275          |
| 18   | 5245          |
| 19   | 6365          |
| 20   | 7670          |

T表象还有一个好处是，对于`T`量子数的5种情况，我们可以只用一个`tag`标记。由此，我们可以得出如下标记方式
```c++
struct MatEle_t
{
    uint32_t tag;
    std::array<float, 5> value;
};
```
最终占用内存大致上是必须存储的矩阵元内存的`6/5`即`1.2`倍。

最终实现见`include/threebody.hpp`，`Emax = 14`时，所需内存如下（包括tag）

| E3max | NO1BME (MB) | NO2BME (MB) |
| ----- | ----------- | ----------- |
| 12    | 5.63539     | 86.5716     |
| 13    | 9.70995     | 174.568     |
| 14    | 16.2185     | 339.876     |
| 15    | 26.2932     | 636.863     |
| 16    | 41.4085     | 1156.55     |
| 17    | 63.3747     | 2030.04     |
| 18    | 94.3432     | 3458.05     |
| 19    | 136.726     | 5705.85     |
| 20    | 193.136     | 9146.49     |
| 21    | 266.207     | 14228       |
| 22    | 358.466     | 21530.7     |
| 23    | 472.031     | 31673.3     |
| 24    | 608.447     | 45388.9     |
