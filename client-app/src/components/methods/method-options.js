/*
 * Helpers for showing a reaction method: option labels, and reaction table
 * components with their amounts. The amounts come from the reaction table (the
 * API reads them on every request), so they are shown exactly as the table
 * shows them, with the table's units.
 */

export const ROLE_LABELS = {
  REACTANT: "Reactant",
  REAGENT: "Reagent",
  SOLVENT: "Solvent",
};

/**
 * The label of a dropdown value.
 * @param {object | undefined} options The options from `useMethodOptions`.
 * @param {string} group The dropdown, e.g. "additionSpeed".
 * @param {string | null} value The value, e.g. "DROPWISE".
 * @returns {string} The label, or the value itself if it isn't known.
 */
export const optionLabel = (options, group, value) =>
  options?.[group]?.find((option) => option.value === value)?.label ??
  value ??
  "";

/**
 * Turns an empty input into null, which the API reads as "not set".
 * @param {*} value The input's value.
 * @returns {*} The value, or null if it's empty.
 */
export const blankToNull = (value) =>
  value === "" || value === undefined ? null : value;

/**
 * A reaction table component's identity, as the API takes it.
 * @param {{ role: string, key: string }} component
 * @returns {{ role: string, key: string }}
 */
export const componentRef = ({ role, key }) => ({ role, key });

/**
 * A string that identifies a reaction table component, for React keys and
 * comparisons.
 * @param {{ role: string, key: string }} component
 * @returns {string}
 */
export const componentId = ({ role, key }) => `${role}:${key}`;

/** "0.54" and "g" -> "0.54 g"; nothing if there's no value. */
const withUnit = (value, unit) =>
  value ? `${value} ${unit ?? ""}`.trim() : "";

/**
 * A component's amounts as the reaction table shows them: a solvent's volume, a
 * liquid's volume and moles, or anything else's mass and moles.
 * @param {object} component A component from the method response.
 * @param {string | null} form How it's added (an AdditionForm value).
 * @returns {string} e.g. "0.54 g, 5.00 mmol", or "" if there are none.
 */
export const componentAmounts = (component, form) => {
  if (component.inTable === false) return "";
  if (component.role === "SOLVENT") {
    return withUnit(component.volume, component.volumeUnit);
  }
  const moles = withUnit(component.amount, component.amountUnit);
  const measure =
    form === "LIQUID" && component.volume
      ? withUnit(component.volume, component.volumeUnit)
      : withUnit(component.mass, component.massUnit);
  return [measure, moles].filter(Boolean).join(", ");
};

/**
 * A component's name with its amounts, e.g. "Benzylamine (0.54 g, 5.00 mmol)".
 * @param {object} component A component from the method response.
 * @param {string | null} form How it's added.
 * @returns {string}
 */
export const componentLabel = (component, form) => {
  const amounts = componentAmounts(component, form);
  const name = component.name || "Unnamed component";
  return amounts ? `${name} (${amounts})` : name;
};
