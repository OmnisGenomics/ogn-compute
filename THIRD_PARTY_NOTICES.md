# OGN Compute v0.1.0 third-party notices

## libdivsufsort

The FM-index uses the 32-bit index API of [libdivsufsort](https://github.com/y-256/libdivsufsort/archive/2.0.1.tar.gz).
The build and installed CMake package resolve the dependency externally.
This source package contains no libdivsufsort source code, headers,
libraries, executables or Debian packaging files.

The reference build used `libdivsufsort-dev:amd64` and
`libdivsufsort3:amd64` version `2.0.1-6`. Its FM example linked dynamically
to `libdivsufsort.so.3`. The attribution and MIT terms below come from
that package's copyright record. They apply to the identified third-party
material. See [LICENSE](LICENSE) for the terms of authorized OGN Compute distributions.

### Attribution and license

```text
Files: *
Copyright: © 2003-2008 Yuta Mori
License: MIT

Files: debian/*
Copyright: © 2014 Fabian Klötzl <kloetzl@evolbio.mpg.de>
License: MIT

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the "Software"),
to deal in the Software without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Software, and to permit persons to whom the
Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included
in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
```
