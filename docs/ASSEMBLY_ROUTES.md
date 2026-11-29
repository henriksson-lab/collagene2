# Assembly routes

Open **Assembly route** from a selected saved material origin or a saved run's
product details, then choose **Show route**. The view follows that exact retained
product's recipe. It does not use whichever sequence happens to be in the viewer.

Expand a stage to see its operation and recorded result. **Actual operand
occurrences** lists each source use separately, including repeated uses of the
same saved product. Equal DNA under different events stays separate. Unrelated
branches of a retained plan are excluded from the selected route.

Recorded results describe the saved run or recipe. Showing a route does not
reconstruct material or check current availability. Use ordinary fresh material
inspection and plan verification before continuing a design. Recipe dependencies
also do not establish per-base incorporation, isolation or experimental success.

A partial view lists **Unshown direct dependencies** and the reached display
limits. Those counts cover direct omitted source uses, not every ancestor beyond
the frontier. **Export route JSON** preserves all retained identities, occurrences,
limits and omissions. Editing the workspace or changing the selected product
requires a new projection before export.

The MCP equivalent is `inspect_assembly_route` with an immutable workspace
reference and an explicit native saved-material selection. It returns bounded
pages and a complete retained JSON artifact without publishing material.
