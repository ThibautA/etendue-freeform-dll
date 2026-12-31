# etendue_freeform

A user-defined surface for OpticStudio, in sequential mode. It traces a surface that combines an XY polynomial shape with an XY polynomial phase.

## Install

1. Download `etendue_freeform.dll`.
2. Copy it to `Documents\Zemax\DLL\Surfaces`.
3. Open your `.zmx` file.

You need 64-bit Windows 10 or later.

## Build it yourself

With Zig:

    zig cc -target x86_64-windows-gnu -shared -O2 -s -o etendue_freeform.dll etendue_freeform.c

With Visual Studio, in the "x64 Native Tools Command Prompt" (we have not tested this command):

    cl /O2 /LD etendue_freeform.c

The comments at the top of `etendue_freeform.c` describe the parameters of the surface.

## Status

We checked the calculation with our own ray-tracing tools. We have not yet tested the DLL inside OpticStudio, so please open an issue if something does not work.

SHA-256 of the DLL: `99ed1b1e06e5e39be6a5180d6eb40d2c8379eb78713efcc1e0cd52385a39e195`

OpticStudio and Zemax are trademarks of their owner. This project is not affiliated with them.
