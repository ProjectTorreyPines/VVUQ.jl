# Lists of the pedestal workflow

No list is shipped yet. Format, one steady phase per line (`#` starts a comment):

```
# device shot time_ms regime [t_start_ms=... t_end_ms=...]
D3D 123456 3000 ELMy t_start_ms=2800 t_end_ms=3200
```

The fourth column, which other workflows use for the confinement mode, holds the regime label here; metrics are
reported per regime. Further `name=value` columns are kept with the slice (`VVUQ.extra_value`).

A list is added by putting the file in this folder and declaring it under `[lists.<name>]` in `../workflow.toml` with
its SHA-256 checksum.
