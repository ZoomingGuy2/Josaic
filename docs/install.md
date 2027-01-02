# Install

There is nothing to install in the usual sense: download the package for your computer, unpack it, and run the program
in it.

| Computer | Package | Needs at least |
|---|---|---|
| Windows | `windows-x64` | Windows 10 |
| Mac with Apple Silicon | `macos-arm64` | macOS 11.0 |
| Mac with Intel processor | `macos-x86_64` | macOS 10.15 |
| Linux, Intel or AMD | `linux-x64-rhel6` | glibc 2.12 (any common distribution since 2011) |
| Linux, ARM | `linux-arm64-rhel7` | glibc 2.17 (any common distribution since 2014) |

All of them are on the page of the [latest release](https://github.com/ZoomingGuy2/Josaic/releases/latest). They are
built from the same code and give the same results. An Intel or AMD processor needs AVX2 for the fast engine; Intel Core
has it since 2013, and every AMD Ryzen has it. On an older one Josaic uses its previous engine, which is slower.

## Linux

Unpack the package into a folder of its own, because it does not bring one:

```sh
mkdir ~/josaic
cd ~/josaic
tar xf ~/Downloads/Josaic-*-linux-x64-rhel6.tar.gz
bin/josaic --version
```

The last line shows the version if everything works. Keep the folders `bin` and `lib` together, because the program loads a
library from `lib`.

To type only `josaic` from any folder, add the program to your search path and open a new terminal:

```sh
echo 'export PATH="$HOME/josaic/bin:$PATH"' >> ~/.bashrc
```

## macOS

```sh
mkdir ~/josaic
cd ~/josaic
tar xf ~/Downloads/Josaic-*-macos-arm64.tar.gz
bin/josaic --version
```

If the system refuses to open the program, because it does not know the developer, run this once:

```sh
xattr -dr com.apple.quarantine bin/josaic
```

To type only `josaic` from any folder, open a new terminal after

```sh
echo 'export PATH="$HOME/josaic/bin:$PATH"' >> ~/.zshrc
```

## Windows

Open PowerShell (Start menu, type `powershell`) and run this, with the version that you downloaded:

```powershell
cd ~
Expand-Archive Downloads\Josaic-v1.3.0-windows-x64.zip -DestinationPath josaic
josaic\bin\josaic.exe --version
```

If SmartScreen warns, choose **More info → Run anyway**.

To type only `josaic` from any folder, choose *Edit environment variables for your account* in the Start menu, select
`Path`, *Edit*, *New*, and enter the folder, for example `C:\Users\YourName\josaic\bin`. Then open a new window.

## What is in the package

| Folder | Content |
|---|---|
| `bin/` | The command-line program `josaic` |
| `docs/` | This manual as text files, and [all examples](examples.md), in `docs/examples` |
| `lib/`, `include/` | The [C++ library](API.md) for applications and [repeated trials](API.md#repeated-trials) |
| `CHANGELOG.md` | What changed in each version |

The Linux packages are built with an old compiler, so that `josaic` also runs on old systems. The library in them only fits programs built with that compiler. For your own
program on Linux, [build the library](DEVELOPMENT.md#install-the-library) with yours.

Each package on the release page has a file `.sha256` with its checksum. On Linux, `sha256sum -c` followed by the name of
that file tells you whether the download is complete; on a Mac it is `shasum -a 256 -c`.

**A new version:** unpack it into a new folder and change the search path.
[Updating](compatibility.md) says what changes. **To remove Josaic,** delete its folder.

## Build it yourself

This is only needed if you want to change the program or if there is no package for your computer. You need Git, Python 3,
CMake 3.21 or newer, and GCC or Clang:

```sh
git clone https://github.com/ZoomingGuy2/Josaic.git
cd Josaic
cmake -S . -B build/dev -DCMAKE_BUILD_TYPE=Release
cmake --build build/dev --parallel 4
build/dev/josaic --version
```

[Build and test](DEVELOPMENT.md) covers Windows, the tests and the C++ library.

## TimEx and other tools

Some tools, such as TimEx, start a program called `josim`, and scripts written for JoSIM start `josim-cli`. Josaic has the
same options and does not care about its own name, so you can give such a tool a link with the name that it expects. On
Linux and macOS:

```sh
ln -s ~/josaic/bin/josaic ~/josaic/bin/josim
```

The link follows when you replace the program by a newer one. On Windows, copy `josaic.exe` to `josim.exe` in the same
folder.

Now [simulate your first pulse](first_simulation.md).
