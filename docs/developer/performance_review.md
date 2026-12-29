# Performance and reproducibility

## Development environments

The project uses the root Pixi lock for development and release builds.
See the [development guide](development.md) for setup and the
[testing guide](testing_guide.md) for checks to run before a pull request.

## Comparing performance

Record the revision, environment, hardware, dataset size and cache state with each result.
Separate one-time setup costs from repeated execution. Report elapsed time and
peak memory alongside the checks used to establish equivalent outputs.

The [original performance review](https://github.com/Austin-s-h/sirnaforge/blob/8fb8066a6ca6b8b6488d3a36567a85d76419053f/docs/developer/performance_review.md)
preserves the Pixi container comparison, backend evaluations and raw measurement tables.
Those results describe the evaluated revisions and hardware. They are historical
measurements, not current performance guarantees.
