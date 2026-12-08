// registry.mjs -- spec 注册表（独立模块，避免 run.mjs 与 specs 循环导入）
export const SPECS = {};
export function define(name, def) {
  if (SPECS[name]) throw new Error(`spec 重复定义: ${name}`);
  SPECS[name] = def;
}
