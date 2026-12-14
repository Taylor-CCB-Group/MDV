import {
    CompositeLayer,
    type GetPickingInfoParams,
    type Layer,
    type LayerProps,
    type LayersList,
    type PickingInfo,
} from "@deck.gl/core";
import type { ScatterplotLayerProps } from "@deck.gl/layers";
import { ScatterplotLayer } from "@deck.gl/layers";
import { DensityLayer } from "@intraspatial/deck";
import { HeatmapLayer } from "deck.gl";
import type { ContourLayerProps } from "@/react/contour_state";
import { TriangleLayerContours } from "./HeatmapContourExtension";
import { contourToDensityProps } from "./intraspatialDensity";
import { MdvScatterplotLayer } from "./MdvScatterplotLayer";
import { type PositionColumns, sharedPositionsAxes } from "./sharedPositions";
import { isWebGPULayer } from "./wgslLayerExtension";

export type SpatialLayerProps = ScatterplotLayerProps & {
    //pending typing that allows for other kinds of layers etc
    contourLayers: ContourLayerProps[];
    highlightedData?: number[];
    highlightLineWidth?: number;
    highlightRadiusScale?: number;
    highlightLineColor?: [number, number, number];
    /** The points' columns, for every row; the points and the density share one GPU copy. */
    positionColumns?: PositionColumns | null;
};

/**
 * The density sublayers for `contourLayers`. `subLayerProps` is the parent composite's
 * `getSubLayerProps`, which supplies the model matrix and the other props deck forwards.
 *
 * TriangleLayerContours is GLSL-only. On WebGPU, contours are @intraspatial/deck's
 * DensityLayer instead: KDE splatting in data units with a WGSL presentation shader,
 * converted from the heatmap props in `intraspatialDensity.ts`.
 */
function densitySubLayers(
    layer: CompositeLayer,
    contourLayers: ContourLayerProps[],
    positionColumns: PositionColumns | null | undefined,
    subLayerProps: (props: ContourLayerProps) => any,
): Layer[] {
    const isWebGPU = isWebGPULayer(layer);
    // the chart's points, already on the GPU, in place of an upload of the same columns
    const shared = (x: unknown, y: unknown) =>
        isWebGPU && positionColumns && positionColumns.x === x && positionColumns.y === y
            ? sharedPositionsAxes(layer.context.device, positionColumns)
            : null;
    const contourSubLayerProps = {
        triangle: {
            type: TriangleLayerContours,
        },
    };
    return contourLayers
        .filter((l) => l)
        .map((props) => {
            const { extensions, ...p } = subLayerProps(props);
            if (isWebGPU) {
                const density = contourToDensityProps(p);
                return new DensityLayer({ ...density, positions: shared(density.x, density.y) });
            }
            return new HeatmapLayer({
                ...p,
                _subLayerProps: {
                    ...contourSubLayerProps,
                    "triangle-layer": {
                        contourOpacity: p.contourOpacity,
                        contourFill: p.contourFill,
                        fillOpacity: p.fillOpacity,
                    },
                },
            });
        });
}

export type DensityOverlayLayerProps = Pick<LayerProps, "id" | "modelMatrix" | "pickable"> & {
    contourLayers: ContourLayerProps[];
    /** The points' columns, for every row, whose GPU copy the density reads (see `SpatialLayer`). */
    positionColumns?: PositionColumns | null;
};

/**
 * Density contours on their own, for a chart that lists them as a layer apart from the
 * points (the SpatialData chart's "Density"). Other charts draw them inside `SpatialLayer`.
 */
export class DensityOverlayLayer extends CompositeLayer<DensityOverlayLayerProps> {
    static layerName = "DensityOverlayLayer";
    renderLayers(): LayersList {
        return densitySubLayers(this, this.props.contourLayers, this.props.positionColumns, (p) =>
            this.getSubLayerProps(p),
        );
    }
}

export default class SpatialLayer extends CompositeLayer<SpatialLayerProps> {
    static layerName = "SpatialLayer";
    static defaultProps = ScatterplotLayer.defaultProps;
    constructor(props: SpatialLayerProps) {
        super(props);
    }
    /**
     * A point's row as the pick's `object`, as deck gives for an array of rows but not for the
     * typed array of rows the points are drawn from. A layer drawing some of the rows (a grid
     * cell's, see `subsetPointsLayer`) is picked by position among them, not among all the rows.
     */
    getPickingInfo(params: GetPickingInfoParams): PickingInfo {
        const info = super.getPickingInfo(params);
        const { data } = this.props;
        if (info.index >= 0 && params.sourceLayer?.props.data === data && data instanceof Uint32Array) {
            info.object = data[info.index];
        }
        return info;
    }
    renderLayers(): Layer<SpatialLayerProps> | LayersList {
        // order matters here, we should make a ui where we can easily control it
        const {
            contourLayers,
            highlightedData = [],
            highlightLineWidth = 1,
            highlightRadiusScale,
            highlightLineColor = [255, 255, 255],
        } = this.props;
        const densityLayers = densitySubLayers(this, contourLayers, this.props.positionColumns, (p) =>
            this.getSubLayerProps(p),
        );
        return [
            // add 'grey-out' layer here... that implies a different type of data being passed.
            // it might want to know about background_filter...

            new MdvScatterplotLayer(
                this.getSubLayerProps({
                    ...this.props,
                    // ...this.props was not including `data`, so we need to add it manually
                    // How many more props are going to need manual intervention like this?
                    // (could use something like Object.assign())
                    // As this develops further, we probably don't want to be using the same props as ScatterplotLayer anyway;
                    // sub-layers will be more explicit about what they need.
                    data: this.props.data,
                    id: "spatial.scatterplot",
                }),
            ),
            highlightedData.length > 0
                ? new MdvScatterplotLayer(
                      this.getSubLayerProps({
                          ...this.props,
                          data: highlightedData,
                          id: "spatial.highlight",
                          filled: false,
                          stroked: true,
                          pickable: false,
                          radiusScale: highlightRadiusScale ?? this.props.radiusScale,
                          getLineWidth: highlightLineWidth,
                          getLineColor: highlightLineColor,
                          lineWidthMinPixels: 1,
                      }),
                  )
                : null,
            // consider trying to render density map at lower resolution, then upscaling on debounce.
            ...densityLayers,
        ].filter(Boolean) as LayersList;
    }
}
