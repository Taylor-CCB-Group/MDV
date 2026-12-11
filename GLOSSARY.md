# MDV

MDV is a multi-dimensional data viewer: projects hold datasources and views, and computed nodes derive new data from them.

## Language

### Computed graph

**Derived data**:
What a **Computed node** produces rather than loads: columns and tables, and also rasters (tensors, label images), shapes, and other forms as **Ops** need them.
_Avoid_: computed column (for anything other than a derived column)

**Computed node**:
One **Op** with its parameters and inputs, producing **Derived data**.
_Avoid_: computed column (for the node itself), step

**Op**:
A kind of operation a **Computed node** can run, such as zonal statistics. Many nodes can use the same **Op** with different parameters and inputs.
_Avoid_: operator, function

**Op descriptor**:
What an **Op** says about itself so a person, the graph view or an agent can understand and configure it without running it: its label, category, help, **Ports** and parameters.
_Avoid_: op metadata, op spec

**Port**:
A named input or output of an **Op**, with the kind of data it takes or gives.
_Avoid_: slot, socket

**Pull**:
Asking for a **Computed node**'s **Derived data**, which makes the node compute if its result isn't already available. Opening a node's output or showing it in a chart pulls it; seeing the node in the graph view does not.
_Avoid_: run, trigger (for this implicit request)

**Analysis**:
A self-contained group of **Computed nodes**, with the **Derived data** they produce, saved and versioned together. No **Computed node** in one **Analysis** reads from or writes to the same **Derived data** as a node in another.
_Avoid_: unit, subgraph, pipeline, computed graph (for one group)
