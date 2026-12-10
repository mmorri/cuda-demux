file(READ "${PTX}" code)
file(WRITE "${HEADER}" "#pragma once\ninline constexpr char pod5_ptx[] = R\"PTX(${code})PTX\";\n")
