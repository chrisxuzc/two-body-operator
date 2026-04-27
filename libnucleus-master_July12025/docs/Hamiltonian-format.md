# 哈密顿量文件格式

现在使用的哈密顿量中，有的有单体非对角元，有的没有。对于没有单体非对角元的哪些哈密顿量，单粒子能加上两体相互作用就是完整的哈密顿量。对于有单体非对角元的哈密顿量，单体加上两体是完整的哈密顿；此时单粒子能就可以用来做一些额外的事情。例如 HartreeFock 基中，单粒子能就不等于单体部分的对角元。代码的设计思路也是这样的，所以在某些地方需要根据是否有单体部分而做不同的处理。


你可以自定义继承自`InteractionReader`的某个`xxxReader`类用于读写某种格式的相互作用文件。
```cpp
struct InteractionReader
{
    struct V1bItem
    {
        int a, b;
        double v;
    };
    struct V2bItem
    {
        int a, b, c, d;
        int J;
        double v;
    };
    // for some interaction format, we need to calculate Trel
    virtual bool need_Trel() { return false; }
    virtual double zero_body() { return 0.; }
    // for most file format, it doesn't contains one-body terms
    virtual bool has_onebody() { return false; }
    virtual bool eof1b() { return true; };
    virtual V1bItem nextV1b() { return V1bItem{0, 0, 0.}; };
    virtual bool eof2b() = 0;
    virtual V2bItem nextV2b() = 0;
    virtual JBasisSet get_basis() = 0;
    virtual Isotope get_core() { return Isotope(0, 0); };
};
```
正如其定义一样，继承自`InteractionReader`的类必须要实现的函数有`eof2b, nextV2b, get_basis`。对于大多数的相互作用格式，是够用的。`nextV2b`表示读取下一个相互作用矩阵元，`eof2b`表示结束读取相互作用；`get_basis`表示读取单粒子基的部分，实现方式可以参考我已经写好的一些`Reader`类。`nextV2b`不必考虑交换顺序的相位问题，这会在`Hamiltonian::setup(Interaction &reader)`函数中被处理。

如果某种哈密顿量格式具有单体部分，那么你需要重写`has_onebody, eof1b, nextV1b`函数。另外有时也有零体部分，需要重写`zero_body`函数。实现方式可以参考我代码中的`ExOsloReader`类。

`get_core`除了kshell那样的价空间相互作用外，采取默认的返回`Isotope(0,0)`就好。

## 代码的一些已经定义的`xxxReader`

- `GHFReader`，组里的Gamow Hartree-Fock程序的输出文件格式。
- `KshellSntReader`，kshell程序的`.snt`文件格式。

## 关于Oslo格式

所谓Oslo文件格式就是我们的`vrenorm`程序所生产的哈密顿量格式。它通常包含单粒子文件和两体相互作用文件，同时，在具体计算中，它是依赖于粒子数的，如果要做质心修正，那么它还依赖于所谓的Lawson参数。所以使用Oslo文件的方式如下
```c++
OsloReader reader(sp_file, int_file, A, beta);
```

我自定义了`OsloPack`来将Oslo格式打包为二进制格式，对于`Nmax = 12`的相互作用，它可以将文件体积压缩到约`1/4`，并将文件读取时间从1分多钟加速到几秒钟。`tools/`文件夹下有一个小程序`oslopack`可以进行打包工作，而使用打包后的相互作用文件的方式为
```c++
OsloPack::Reader reader(sp_file, int_file, A, beta);
```

除此之外还有一种`minipack`格式，去掉了轨道标号和pipj的零矩阵元，它的读取依赖于特定的单粒子轨道顺序，只有按照Oslo的轨道顺序读取才是合理的。使用时请务必小心。
```c++
Hamiltonian H;
H.read_minipack(int_file, A, beta);
```