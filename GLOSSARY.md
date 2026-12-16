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
What an **Op** says about itself so a person, the graph view or an agent can understand and configure it without running it: its label, category, help, **Ports** and parameters. MDV takes the shape from intraspatial, so the two share one vocabulary.
_Avoid_: op metadata, op spec

**Port**:
A named input or output of an **Op**, with the kind of data it takes or gives.
_Avoid_: slot, socket

**Pull**:
Asking for a **Computed node**'s **Derived data**, which makes the node compute if its result isn't already available. Opening a node's output or showing it in a chart pulls it; seeing the node in the graph view does not.
_Avoid_: run, trigger (for this implicit request)

**Graph view**:
The read-only view of a project's **Computed nodes**: what each reads and writes, its **Op** and parameters, and whether it's computing, in a panel over the bottom of the view. Seeing a node there doesn't **Pull** it.
_Avoid_: node editor, provenance panel (for this view)

**Analysis**:
A self-contained group of **Computed nodes**, with the **Derived data** they produce, saved and versioned together. No **Computed node** in one **Analysis** reads from or writes to the same **Derived data** as a node in another.
_Avoid_: unit, subgraph, pipeline, computed graph (for one group)

### Reading images

**Image source**:
An image a **Computed node** reads, outside the graph: a reference to one image in a project's data, whose channels, resolutions and placement come from the image itself. Each node that reads it chooses its own **Read options**.
_Avoid_: image node, raster input (for the image as a whole)

**Read option**:
A choice a **Computed node** makes about how it reads an **Image source**: which channels, at what resolution, and where pixels count (**Acquired area**, **Mask**). It belongs to the reading node, not to the image, so two nodes can read one image differently.
_Avoid_: image setting, source property

**Acquired area**:
Where an image holds measured pixels: wherever any of its channels is non-zero. It is a **Read option**, on by default, that limits a node's statistics to the area the instrument scanned.
_Avoid_: support (for this rule), valid area

**Mask**:
A second image, often a tissue labels image or another image's **Acquired area**, that limits where a node reads an **Image source**: only where any of the mask's channels is non-zero. It is a **Read option** given as an extra input, and lines up with the image by its transformation in their shared coordinate system, not by sharing its pixels.
_Avoid_: support (for the mask), tissue (for masks in general)

**Coarse preview**:
**Derived data** computed from a coarser resolution of an **Image source** than full resolution: fast, and marked as provisional until it is computed again at full resolution.
_Avoid_: draft, approximation

### Storage

**Repository**:
A project's versioned store of what MDV writes, such as **Analyses**, kept beside the source data MDV only reads. Each save is a commit to it.
_Avoid_: store (for the repository as a whole), database
