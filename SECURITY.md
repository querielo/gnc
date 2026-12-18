# Reporting a security issue

Report potential vulnerabilities privately to the maintainer using the correspondence address in the [manuscript](paper/manuscript.md) or GitHub private vulnerability reporting if enabled. Include the GNC version, platform, build settings and a minimal synthetic reproducer. Omit private sequence data and credentials.

Run `make test-san` on Linux for sanitizer builds and corruption tests. Archive integrity checks detect corruption. They do not authenticate the publisher of an archive.
