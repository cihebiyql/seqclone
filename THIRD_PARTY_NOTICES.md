# Third-Party Licenses & Notices

SeqClone is licensed under the MIT License (see [LICENSE](./LICENSE)).
This file is auto-generated and CI-enforced via `packaging/collect_third_party_notices.py --check` against `packaging/license_ci_policy.json` (schema `1.0.0`, audit date `2026-12-25`).

> Zero GPL / AGPL / Academic-NonCommercial / Proprietary dependencies are permitted anywhere in Python runtime or npm lockfiles. Any violation fails CI immediately.

---

## 1. Frontend Runtime & Emitted CSS Dependencies (Full Verbatim Notices)

| Package | Version | License |
| :--- | :--- | :--- |
| `lucide-react` | `0.475.0` | ISC |
| `react` | `19.3.1` | MIT |
| `react-dom` | `19.3.1` | MIT |
| `scheduler` | `0.28.0` | MIT |
| `tailwindcss` | `4.3.5` | MIT |

### lucide-react (0.475.0) - ISC

```text
ISC License

Copyright (c) for portions of Lucide are held by Cole Bemis 2013-2022 as part of Feather (MIT). All other copyright (c) for Lucide are held by Lucide Contributors 2022.

Permission to use, copy, modify, and/or distribute this software for any
purpose with or without fee is hereby granted, provided that the above
copyright notice and this permission notice appear in all copies.

THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF
OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
```

### react (19.3.1) - MIT

```text
MIT License

Copyright (c) Meta Platforms, Inc. and affiliates.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### react-dom (19.3.1) - MIT

```text
MIT License

Copyright (c) Meta Platforms, Inc. and affiliates.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### scheduler (0.28.0) - MIT

```text
MIT License

Copyright (c) Meta Platforms, Inc. and affiliates.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### tailwindcss (4.3.5) - MIT

```text
MIT License

Copyright (c) Tailwind Labs, Inc.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

---

## 2. Python Runtime Dependencies (Installed Separately via PyPI)

| Package | Specifier | License | Project URL |
| :--- | :--- | :--- | :--- |
| `fastapi` | `>=0.115.0` | MIT | https://github.com/fastapi/fastapi |
| `httpx` | `>=0.27.0` | BSD-3-Clause | https://github.com/encode/httpx |
| `mcp` | `>=1.26.0` | MIT | https://github.com/modelcontextprotocol/python-sdk |
| `numpy` | `>=1.26.0` | BSD-3-Clause | https://numpy.org |
| `pydantic` | `>=2.7.0` | MIT | https://github.com/pydantic/pydantic |
| `rich` | `>=13.7.0` | MIT | https://github.com/Textualize/rich |
| `typer` | `>=0.12.0` | MIT | https://github.com/fastapi/typer |
| `uvicorn` | `>=0.30.0` | BSD-3-Clause | https://github.com/Kludex/uvicorn |

> **License & IP Compatibility Note**: All bundled frontend assets and Python runtime dependencies of SeqClone use permissive OSI-approved licenses (MIT, BSD-3-Clause, ISC, Apache-2.0, 0BSD, Zlib, CC0-1.0, CC-BY-4.0). No GPL, AGPL, weak-copyleft runtime, or non-commercial dependencies are required or permitted.

## 3. Compliance Policy & Patent/Data Guards

- Automated CI policy: [`packaging/license_ci_policy.json`](./packaging/license_ci_policy.json)
- Active patent/data guards enforced in CI: `PATENT-SAP-US9922164B2` (no MIT/Novartis SAP formula before 2029-06-19), `DATA-CYCPEPTMPDB-NC` (zero CycPeptMPDB bundled), `DATA-UNIMOD-COPYLEFT` (zero Unimod bundled), `WEIGHTS-PROTENIX-V2` (Apache-2.0 Protenix v1 only), `FORMAT-NO-REVERSE-ENG` (open GenBank/mmCIF/JSON storage only).
