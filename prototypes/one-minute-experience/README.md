# One-minute scientific experience prototype

Throwaway UI prototype for the decision ticket **Prototype the one-minute scientific experience**.

It asks which interaction best teaches that CrI₃ and CrI₂ require different magnetic order parameters while keeping assumptions and validation evidence inspectable.

Run it from the repository root:

```bash
python3 -m http.server 4173 --directory prototypes/one-minute-experience
```

Then open <http://localhost:4173/?variant=A>. Use the floating switcher or the left/right arrow keys to compare:

- `A` — Temperature sweep
- `B` — Hidden-order challenge
- `C` — Evidence lens
- `D` — Isometric temperature sweep (a direct 3D-vs-2D clarity test against Variant A)

All displayed behavior is deliberately labelled **Illustrative Behavior**. This prototype contains no validated material-specific data and must not be promoted directly to production.

## Verdict

Pending human review. Record the winning interaction and why in the issue, then delete or absorb this prototype.
