import { ScatterplotLayer } from "@deck.gl/layers";
import type { ShaderPlugin } from "@luma.gl/shadertools";
import { isEveryRow, type PositionColumns, sharedPositionsAttribute } from "./sharedPositions";
import { isWebGPULayer, isWGSLLayerExtension } from "./wgslLayerExtension";

type MdvScatterplotProps = {
    /**
     * The columns `getPosition` reads, for every row in order. Given, and while `data` is every
     * row (see `markEveryRow`), positions come from the GPU copy every such layer on this device
     * shares, and `getPosition` is not called. A layer drawing a subset uses `getPosition`.
     */
    positionColumns?: PositionColumns | null;
};

/**
 * deck's ScatterplotLayer, plus WGSL edits from our extensions when on WebGPU, and positions
 * shared with the chart's other layers (`positionColumns`).
 *
 * On WebGL this behaves exactly like ScatterplotLayer: extensions inject GLSL through
 * deck's shader hooks. On WebGPU deck has no WGSL hooks, so each extension that
 * implements `WGSLLayerExtension` edits the WGSL source here instead.
 *
 * Use this (rather than ScatterplotLayer) for any scatterplot that carries MDV's
 * extensions, so that it can render on either backend.
 */
export class MdvScatterplotLayer<DataT = unknown, ExtraProps extends object = object> extends ScatterplotLayer<
    DataT,
    ExtraProps & MdvScatterplotProps
> {
    static layerName = "MdvScatterplotLayer";

    getShaders() {
        const shaders = super.getShaders();
        if (!isWebGPULayer(this)) return shaders;
        let source: string = shaders.source;
        const plugins: ShaderPlugin[] = [...(shaders.plugins ?? [])];
        for (const extension of this.props.extensions) {
            if (!isWGSLLayerExtension(extension)) continue;
            source = extension.transformWGSL(source);
            if (extension.wgslPlugins) plugins.push(...extension.wgslPlugins);
        }
        return { ...shaders, source, plugins };
    }

    /**
     * deck's own, with the shared positions added to the external buffers it reads from
     * `data.attributes`: deck has no other way in for a buffer, and the rows' `data` belongs to
     * the chart, not to this layer.
     */
    protected _updateAttributes() {
        const { data, positionColumns } = this.props;
        const attributeManager = this.getAttributeManager();
        if (!positionColumns || !isEveryRow(data) || !attributeManager) {
            super._updateAttributes();
            return;
        }
        const own = typeof data === "object" && data !== null && "attributes" in data ? data.attributes : null;
        attributeManager.update({
            data,
            numInstances: this.getNumInstances(),
            startIndices: this.getStartIndices(),
            props: this.props,
            transitions: this.props.transitions,
            buffers: {
                ...(typeof own === "object" ? own : null),
                instancePositions: sharedPositionsAttribute(this.context.device, positionColumns),
            },
            context: this,
        });
        this.updateAttributes(attributeManager.getChangedAttributes({ clearChangedFlags: true }));
    }
}
