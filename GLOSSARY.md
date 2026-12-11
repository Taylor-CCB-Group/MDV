# MDV

MDV is a multi-dimensional data viewer: projects hold datasources and views, and computed nodes derive new tables and columns from them.

## Language

### Computed graph

**Computed node**:
One operation with its parameters and inputs, producing derived columns or a derived table.
_Avoid_: computed column (for the node itself), step

**Analysis**:
A self-contained group of **Computed nodes**, with the derived tables and columns they produce, saved and versioned together. No **Computed node** in one **Analysis** reads from or writes to the same table as a node in another.
_Avoid_: unit, subgraph, pipeline, computed graph (for one group)
