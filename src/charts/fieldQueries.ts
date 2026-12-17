import type DataStore from "@/datastore/DataStore";
import { type MultiColumnQuery, RowsAsColsQuery } from "@/links/link_utils";
import type { ChartHost } from "./chartHost";
import type { SerialisedFieldQuery } from "./schemas/ChartConfigSchema";

/**
 * Live queries from their saved form, by `type`. A saved query is any member of
 * `SerialisedFieldQuerySchema`: adding one means a schema member there and an entry here, and the
 * types fail until both exist. Deserialisation goes through this rather than comparing `type`
 * against each query's name, so a new kind (computed columns, see
 * `docs/design/computed-columns.md`) is one entry, not another branch in every walker.
 */
type QueriesByType = { [Q in SerialisedFieldQuery as Q["type"]]: Q };
type FieldQueryType = keyof QueriesByType;
type FieldQueryRegistry = {
    [K in FieldQueryType]: (
        ds: DataStore,
        serialised: QueriesByType[K],
        dataSources?: ChartHost["dataSources"],
    ) => MultiColumnQuery;
};

const fieldQueries: FieldQueryRegistry = {
    // not `RowsAsColsQuery.fromSerialized` itself, so spies on it still see the call
    RowsAsColsQuery: (ds, serialised, dataSources) => RowsAsColsQuery.fromSerialized(ds, serialised, dataSources),
};

function isFieldQueryType(type: unknown): type is FieldQueryType {
    return typeof type === "string" && Object.hasOwn(fieldQueries, type);
}

/**
 * Whether `value` is a saved query of a registered type. Only the `type` is checked: chart configs
 * also carry `type` (the chart's), and registered query types must not collide with those.
 */
export function isSerialisedFieldQuery(value: unknown): value is SerialisedFieldQuery {
    return !!value && typeof value === "object" && "type" in value && isFieldQueryType(value.type);
}

/** The live query for a saved one. Throws if the query can't be made, e.g. its link is gone. */
export function deserialiseFieldQuery<K extends FieldQueryType>(
    ds: DataStore,
    serialised: QueriesByType[K] & { type: K },
    dataSources?: ChartHost["dataSources"],
): MultiColumnQuery {
    const make: FieldQueryRegistry[K] = fieldQueries[serialised.type];
    return make(ds, serialised, dataSources);
}
